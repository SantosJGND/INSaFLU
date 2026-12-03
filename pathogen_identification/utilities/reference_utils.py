import gzip
import logging
import ntpath
import os
import re
import shutil
import subprocess
import sys
import time
from abc import ABC, abstractmethod
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, Iterator, List, Optional, Set, Tuple

import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from django.conf import settings
from django.contrib.auth.models import User
from django.core.files.temp import NamedTemporaryFile
from django.db import transaction
from django.db.models import Q

from constants.constants import (Constants, FileExtensions, FileType,
                                 Televir_Metadata_Constants, TypePath)
from managing_files.models import ProcessControler
from managing_files.models import ProjectSample as InsafluProjectSample
from managing_files.models import Reference
from pathogen_identification.models import (MetaReference, PIProject_Sample,
                                            RawReference, RawReferenceMap,
                                            ReferenceMap_Main, ReferenceSource,
                                            ReferenceSourceFile,
                                            ReferenceSourceFileMap,
                                            ReferenceTaxid, TelefluMapping,
                                            TeleFluProject, TeleFluSample)
from pathogen_identification.utilities.ncbi_tools import (LocalAssembly,
                                                          NCBITools, Passport,
                                                          ReferenceData)
from pathogen_identification.utilities.televir_bioinf import TelevirBioinf
from pathogen_identification.utilities.utilities_general import (
    detect_id_columns, rename_columns_to_standard, simplify_name)
from pathogen_identification.utilities.utilities_pipeline import (
    SoftwareTreeUtils, Utils_Manager)
from pathogen_identification.utilities.utilities_views import teleflu_node_info
from settings.default_software_project_sample import DefaultProjectSoftware
from utils.software import Software
from utils.utils import PathUtils, Utils

min_depth = 1
flank= 10
spacer= 10
################################################################################
############                                      ##############################
############   RECOVER ASSEMBLIES                 ##############################
############                                      ##############################
################################################################################

class RateLimiter:
    """
    Simple rate limiter to prevent hitting NCBI API rate limits.
    """
    def __init__(self, delay_between_calls: float = 0.5):
        self.delay = delay_between_calls
        self.last_call = 0
    
    def wait(self):
        elapsed = time.time() - self.last_call
        if elapsed < self.delay:
            time.sleep(self.delay - elapsed)
        self.last_call = time.time()


# Global rate limiter instance
_rate_limiter = RateLimiter(delay_between_calls=0.5)


class AssemblyStore:
    """
    Class to manage assembly storage and retrieval.
    """
    def __init__(self, store_path: Path, user: Optional[User] = None):
        self.store_path = store_path
        os.makedirs(self.store_path, exist_ok=True)

        self.logger = logging.getLogger(__name__)
        self.logger.setLevel(logging.DEBUG)
        handler = logging.StreamHandler()
        handler.setLevel(logging.DEBUG)
        formatter = logging.Formatter('%(asctime)s - %(name)s - %(levelname)s - %(message)s')
        handler.setFormatter(formatter)
        self.logger.addHandler(handler)
        self.logger.propagate = False

        self.ncbi = NCBITools(user=user)

    def register_assembly(self, local_assembly: LocalAssembly, cache = False):
        """
        Register a local assembly by adding it to the database.
        """
        
        try: 
            with transaction.atomic():

                taxid, _created = ReferenceTaxid.objects.get_or_create(
                    taxid=str(local_assembly.taxid)
                )

                reference_source_file, _ = ReferenceSourceFile.objects.get_or_create(
                    file = local_assembly.file_path,
                    owner = None, 
                    description = local_assembly.description,
                    is_cache = cache
                )

                reference_source, _ = ReferenceSource.objects.get_or_create(
                    taxid = taxid,
                    accid = str(local_assembly.accession),
                    description = local_assembly.description,
                )

                source_map, _ = ReferenceSourceFileMap.objects.get_or_create(
                    reference_source = reference_source, 
                    reference_source_file = reference_source_file
                )

            self.logger.info(f"Registered assembly for taxid {local_assembly.taxid} and accession {local_assembly.accession}")

        except Exception as e:
            self.logger.error(f"Error registering assembly: {e}")


    def get_assembly_path(self, taxid: str) -> str:

        return str(self.store_path / taxid)

    def retrieve_local_assembly(self, passport: Passport) -> Optional[LocalAssembly]:
        """
        Check if the assembly for the given taxid exists in the assembly store.
        """
        taxid_subdir = self.get_assembly_path(str(passport.taxid))

        # Assuming the first file is the assembly file
        assembly_file = os.path.join(taxid_subdir, f"{passport.prefix}_sequence.fasta.gz")

        if not os.path.exists(assembly_file):
            self.logger.warning(f"No assembly file found for taxid {passport.taxid} and accession {passport.accession}")
            return None
        accid = passport.accession

        return LocalAssembly(taxid=passport.taxid, accession=accid, file_path=assembly_file) if assembly_file else None


    def retrieve_assembly(self, passport: Passport, reference_data: Optional[ReferenceData] = None, include_term: Optional[str] = None, exclude_term: Optional[str] = None) -> Optional[LocalAssembly]:
        """
        Retrieve the assembly for the given taxid, either from local storage or NCBI.
        """
        # First, check if the assembly is available locally
        local_assembly = self.retrieve_local_assembly(passport)

        if local_assembly:
            self.logger.info(f"Using local assembly for taxid {passport.taxid}: {local_assembly.file_path}")
            return local_assembly
        
        # If not found locally, fetch from NCBI
        self.logger.info(f"Fetching assembly for taxid {passport.taxid} from NCBI...")
        #
        if reference_data is None: 
            reference_data = self.ncbi.query_sequence_databases(passport, include_term=include_term, exclude_term=exclude_term)
        assembly_dir = self.get_assembly_path(str(passport.taxid))
        os.makedirs(assembly_dir, exist_ok=True)

        assembly_file_path = os.path.join(assembly_dir, f"{reference_data.prefix}_sequence.fasta.gz")
        success_dl = self.ncbi.retrieve_sequence_databases(reference_data, assembly_file_path, gzipped=True)

        if not success_dl:
            self.logger.error(f"Failed to download assembly for passport {passport.taxid}")
            return None
        
        return LocalAssembly(taxid=passport.taxid, accession=reference_data.accession, file_path=assembly_file_path)

    def match_taxid_to_assembly(
        self,
        df: pd.DataFrame,
        include_term: Optional[str] = None,
        exclude_term: Optional[str] = None
    ) -> List[LocalAssembly]:
        """
        Match taxids from the classification output to their respective assemblies.
        Tracks failed taxids for later retry or debugging.
        """
        
        ids = detect_id_columns(df)
        if ids['taxid_col']:
            df = rename_columns_to_standard(df, taxid_col=ids['taxid_col'], accid_col=ids['accid_col'])
        else:
            raise ValueError(
                "The classification output file must contain a taxonomic ID column "
                "[taxid, taxID or taxon]."
            )

        if not ids['taxid_col'] and not ids['accid_col']:
            raise ValueError(
                "The classification output file must contain a taxonomic ID column "
                "[taxid, taxID or taxon] or an accession column "
                "[assembly_accession, accession, accID or accid]."
            )

        rate_limiter = RateLimiter(delay_between_calls=0.5)
        assemblies_retrieved = []
        
        for index, row in df.iterrows():
            rate_limiter.wait()
            taxid = str(int(row['taxid'])) if ids['taxid_col'] and pd.notna(row.get('taxid')) else None

            accession = str(row['accid']) if ids['accid_col'] and pd.notna(row.get('accid')) else None
            if taxid is None and accession is None:
                self.logger.warning(f"Skipping row {index} due to missing taxid and accession.")
                continue
            
            try:
                self.logger.info(f"Processing taxid {taxid}...")
                reference = None

                if 'nucleotide_id' in row and 'assembly_id' in row:
                    if row['nucleotide_id'] is not None and not pd.isna(row['nucleotide_id']):
                        reference = ReferenceData(
                            taxid=taxid,
                            accession=accession,
                            nucleotide_id=str(int(row['nucleotide_id'])),
                            assembly_id=None
                        )
                    elif row['assembly_id'] is not None and not pd.isna(row['assembly_id']):
                        reference = ReferenceData(
                            taxid=taxid,
                            accession=accession,
                            nucleotide_id=None,
                            assembly_id=str(int(row['assembly_id']))
                        )
                passport = Passport(taxid=taxid, accession=accession)
                local_assembly = self.retrieve_assembly(passport, reference_data=reference, include_term=include_term, exclude_term=exclude_term)

                if local_assembly:
                    assemblies_retrieved.append(local_assembly)

            except Exception as e:
                self.logger.error(f"Error processing row {index}: {e}")
                raise Exception(f"Error processing row {index}: {e}")

        return assemblies_retrieved
    
    def register_assemblies(self, assemblies: List[LocalAssembly], cache = False):
        for assembly in assemblies:
            self.register_assembly(assembly, cache = cache)

####################################################################################
###################                                    #############################
################### TELEFLU FOCUS REFERENCE MANAGEMENT #############################
###################                                    #############################
####################################################################################

def remove_unwanted_chars(description: str):
    unwanted_chars = [",", "}", "{", "[", "]", "(", ")", ":", ";", " ", "'"]
    for char in unwanted_chars:
        if char == " ":
            description = description.replace(char, "_")
        else:
            description = description.replace(char, "")
    return description


def description_to_name(description, keep: int = 4):
    """
    This function takes the description of the reference and returns a name"""

    utils = Utils()

    description = description.split(" ")[:keep]
    description = "_".join(description)

    description = utils.clean_name(description)
    description = remove_unwanted_chars(description)
    return description


def fasta_from_raw_reference(accid, description):
    """
    This function takes the raw reference id and returns the fasta name"""

    description_clean = description_to_name(description)
    fasta_name = f"{accid}_{description_clean}.fasta"

    return fasta_name


def replace_degenerate_bases(sequence):
    degenerate_bases = {
        "R": ["A", "G"],
        "Y": ["C", "T"],
        "S": ["G", "C"],
        "W": ["A", "T"],
        "K": ["G", "T"],
        "M": ["A", "C"],
        "B": ["C", "G", "T"],
        "D": ["A", "G", "T"],
        "H": ["A", "C", "T"],
        "V": ["A", "C", "G"],
        # Exclude 'N' from replacement
    }

    for degenerate, options in degenerate_bases.items():
        if degenerate != "N":
            sequence = sequence.replace(degenerate, options[0])

    return sequence


def add_prefix(description, output_prefix):
    return f"{output_prefix}_{description}"


def add_suffix(description, output_suffix):
    return f"{description}_{output_suffix}"


def process_fasta(
    input_file,
    output_prefix: Optional[str] = None,
    output_suffix: Optional[str] = None,
):
    """
    This function takes a fasta file and replaces degenerate bases with the first base in the list of options.
    """
    records = list(SeqIO.parse(input_file, "fasta"))
    modified_records = []

    for record in records:
        original_sequence = str(record.seq)
        modified_sequence = replace_degenerate_bases(original_sequence)

        # Check if any replacements were made
        if modified_sequence != original_sequence:
            # Create a new SeqRecord with the modified identifier and sequence
            modified_id = record.description

            if output_prefix:
                modified_id = add_prefix(modified_id, output_prefix)
            if output_suffix:
                # Apply the suffix to the modified identifier
                modified_id = add_suffix(modified_id, output_suffix)

            modified_record = SeqRecord(
                seq=Seq(modified_sequence), id=modified_id, description=""
            )
            modified_records.append(modified_record)
        else:
            # If no replacements, keep the original record
            modified_records.append(record)

    with open(input_file, "w") as output_handle:
        SeqIO.write(modified_records, output_handle, "fasta")


def extract_file(accid):
    """ "
    This function takes the accid and returns the fasta file
    Always replace accid_in_file with the accid - formats are specific to source files virosaurus and kraken2.
    """

    utils = Utils()
    televir_bioinf = TelevirBioinf()

    references = ReferenceSourceFileMap.objects.filter(reference_source__accid=accid)

    for reference in references:
        description = reference.reference_source.description
        description_simple = description_to_name(description)
        tmp_fasta = utils.get_temp_file(description_simple, ".fasta")

        source_file = reference.reference_source_file.filepath

        accid_in_file = reference.accid_in_file

        extracted = televir_bioinf.extract_reference(
            source_file, accid_in_file, tmp_fasta
        )
        if extracted:
            ## replace accid_in_file with the accid
            televir_bioinf.replace_in_file(
                tmp_fasta, accid_in_file, accid, starts_with=">"
            )

            return tmp_fasta
        else:
            if os.path.exists(tmp_fasta):
                os.remove(tmp_fasta)


def merge_multiple_refs(references: List[RawReference], output_prefix: str):
    """
    This function takes a list of references and creates a merged fasta file.

    """
    merged_fasta = NamedTemporaryFile(
        prefix=output_prefix, suffix=".fasta", delete=False
    )

    for reference in references:
        fasta_file = extract_file(reference.accid)
        if fasta_file is None:
            continue
        process_fasta(fasta_file)
        with open(fasta_file, "r") as reference_fasta:
            merged_fasta.write(reference_fasta.read().encode())

    merged_fasta.flush()
    merged_fasta.close()

    return merged_fasta.name


def check_metaReference_exists(references: List[RawReference]):
    """
    This function takes a list of references and checks if a meta reference exists
    """

    meta_references = MetaReference.objects.filter(
        project__id=references[0].run.project.id
    )

    metaref_ids = [metaref.metaid for metaref in meta_references]
    reference_ids = [reference.id for reference in references]
    reference_ids_sorted = sorted(reference_ids)
    refid_code = "_".join([str(refid) for refid in reference_ids_sorted])

    if refid_code in metaref_ids:
        return True

    return False


def retrieve_metaReference(references: List[RawReference]):
    """
    This function takes a list of references and checks if a meta reference exists
    """
    meta_references = MetaReference.objects.filter(
        project__id=references[0].run.project.id
    )

    reference_ids = [reference.id for reference in references]
    reference_ids_sorted = sorted(reference_ids)
    refid_code = "_".join([str(refid) for refid in reference_ids_sorted])

    for metaref in meta_references:
        if metaref.metaid == refid_code:
            return metaref

    return None


def create_metaReference(references: List[RawReference]):
    if len(references) == 0:
        return None

    if check_metaReference_exists(references):
        return retrieve_metaReference(references)

    description = (
        f"{references[0].description} {references[0].accid}"
        if len(references) == 1
        else f"combined reference n{len(references)}"
    )
    metaref = MetaReference(
        description=description,
        project=references[0].run.project,
    )
    metaref.save()

    for reference in references:
        raw_ref_map = RawReferenceMap(
            reference=metaref,
            raw_reference=reference,
        )
        raw_ref_map.save()

    return metaref




def check_metaReference_exists_from_ids(reference_ids: List[int]):
    references = RawReference.objects.filter(id__in=reference_ids)
    references = [reference for reference in references]

    return check_metaReference_exists(references)


def create_combined_reference(
    reference_ids: List[RawReference], output_prefix: str
) -> Optional[MetaReference]:
    """
    This function takes a list of references and creates a combined fasta file
    """
    utils = Utils()
    path_utils = PathUtils()
    references = RawReference.objects.filter(id__in=reference_ids)
    references = [reference for reference in references]

    if check_metaReference_exists(references):
        return retrieve_metaReference(references)

    ### create combined fasta
    combined_fasta_name = merge_multiple_refs(references, output_prefix)

    ### create meta reference
    metaref = create_metaReference(references)

    if metaref is None:
        return None

    user_id = references[0].run.project.owner.id

    ### Create reference filename
    combined_fasta_name_final = f"{output_prefix}_{metaref.pk}.fasta"

    ### move the files to the right place
    final_data_path = os.path.join(
        settings.MEDIA_ROOT,
        path_utils.get_path_to_teleflu_reference_file(user_id, metaref.id),
    )

    sz_file_to = os.path.join(
        final_data_path,
        combined_fasta_name_final,
    )
    os.makedirs(final_data_path, exist_ok=True)

    utils.copy_file(
        combined_fasta_name,
        sz_file_to,
    )

    metaref.file_path = sz_file_to
    metaref.save()

    return metaref


def temp_fasta_copy(fasta_filepath: str):
    reference_fasta_temp_file_name = NamedTemporaryFile(prefix="flu_fa_", delete=False)
    with open(fasta_filepath, "r") as reference_fasta:
        reference_fasta_temp_file_name.write(reference_fasta.read().encode())

    reference_fasta_temp_file_name.flush()
    reference_fasta_temp_file_name.close()

    return reference_fasta_temp_file_name.name


def create_genbank_for_fasta(fasta_filepath: str):
    software = Software()
    utils = Utils()

    reference_fasta_temp_file_name = temp_fasta_copy(fasta_filepath)
    reference_fasta_temp_file_name = open(reference_fasta_temp_file_name, "r")

    software.dos_2_unix(reference_fasta_temp_file_name.name)
    software.fasta_2_upper(reference_fasta_temp_file_name.name)
    process_fasta(reference_fasta_temp_file_name.name)

    file_name_cleaned = utils.clean_name(
        ntpath.basename(reference_fasta_temp_file_name.name)
    )
    try:
        temp_genbank_dir = software.run_prokka(
            reference_fasta_temp_file_name.name, file_name_cleaned
        )
    except Exception as e:
        os.unlink(reference_fasta_temp_file_name.name)

        return None

    os.unlink(reference_fasta_temp_file_name.name)

    temp_genbank_file = os.path.join(
        temp_genbank_dir,
        utils.clean_extension(file_name_cleaned) + FileExtensions.FILE_GBK,
    )

    if not os.path.exists(temp_genbank_file):
        utils.remove_dir(temp_genbank_dir)

        return None

    return temp_genbank_file


def check_user_reference_exists(description, accid, user_id):

    description_clean = description_to_name(description)

    query_set = Reference.objects.filter(
        owner__id=user_id, is_obsolete=False, is_deleted=False
    ).order_by("-name")

    if query_set.filter(
        Q(name__icontains=description_clean)
        | Q(reference_genbank_name__icontains=accid)
        | Q(reference_fasta_name__icontains=accid)
    ).exists():
        return True

    return False


def check_reference_exists(accid, user_id):

    query_set = Reference.objects.filter(
        is_obsolete=False, is_deleted=False, owner__id=user_id
    ).order_by("-name")

    if query_set.filter(
        Q(reference_genbank_name__icontains=accid)
        | Q(reference_fasta_name__icontains=accid)
    ).exists():
        return True

    return False


def check_file_reference_submitted(ref_id, user_id):
    # user = User.objects.get(pk=user_id)
    process_controler = ProcessControler()

    process = ProcessControler.objects.filter(
        owner__id=user_id,
        name=process_controler.get_name_file_televir_teleflu_ref_create(
            ref_id=ref_id,
        ),
        is_finished=False,
        is_error=False,
    )
    return process.exists()


def raw_reference_to_insaflu(raw_reference_id: int, user_id: int):
    user = User.objects.get(id=user_id)
    raw_reference = RawReference.objects.get(id=raw_reference_id)
    accid = raw_reference.accid

    description = raw_reference.description

    if check_user_reference_exists(description, accid, user_id):
        return False, None

    reference_fasta = extract_file(accid)

    name = description_to_name(raw_reference.description)
    accid_simple = simplify_name(accid)
    name = f"{accid_simple}_{name}"
    final_fasta_name = fasta_from_raw_reference(accid=accid, description=description)

    if reference_fasta is None:
        return None, None

    success, reference_id = generate_insaflu_reference(
        reference_fasta, name, final_fasta_name, user
    )

    return success, reference_id


def file_reference_to_insaflu(source_reference_id: int, user_id: int):
    user = User.objects.get(id=user_id)
    raw_reference = ReferenceSourceFileMap.objects.get(id=source_reference_id)
    accid = raw_reference.reference_source.accid
    description = raw_reference.reference_source.description

    if check_user_reference_exists(description, accid, user_id):
        return False, None

    reference_fasta = extract_file(accid)

    name = description_to_name(description)
    accid_simple = simplify_name(accid)
    name = f"{accid_simple}_{name}"
    final_fasta_name = fasta_from_raw_reference(accid=accid, description=description)

    if reference_fasta is None:
        return None, None

    success, reference_id = generate_insaflu_reference(
        reference_fasta, name, final_fasta_name, user
    )

    return success, reference_id


def teleflu_to_insaflu_reference(project_id: int, user_id: int):
    user = User.objects.get(id=user_id)
    teleflu_project = TeleFluProject.objects.get(id=project_id)
    if teleflu_project.reference is not None:
        return True, teleflu_project.reference

    metareference = teleflu_project.raw_reference
    reference_fasta = teleflu_project.raw_reference.file_path
    name = metareference.description

    success, reference_id = generate_insaflu_reference(
        reference_fasta, name, os.path.basename(reference_fasta), user
    )

    insaflu_reference = Reference.objects.get(id=reference_id)
    teleflu_project.reference = insaflu_reference
    teleflu_project.save()

    return success, insaflu_reference


def generate_insaflu_reference(
    reference_fasta: str, name: str, final_fasta_name: str, user: User
) -> Tuple[bool, int]:
    utils = Utils()
    path_utils = PathUtils()
    software = Software()
    final_gb_name = final_fasta_name.replace(".fasta", ".gbk")

    temp_genbank_file = create_genbank_for_fasta(reference_fasta)

    if reference_fasta is None:
        return False, None

    ### Create reference

    number_locus = utils.is_fasta(reference_fasta)

    reference = Reference()
    reference.name = name
    reference.owner = user
    reference.is_obsolete = False
    reference.number_of_locus = number_locus
    reference.reference_fasta_name = final_fasta_name
    reference.reference_genbank_name = final_gb_name
    reference.save()

    ## move the files to the right place
    final_data_path = os.path.join(
        settings.MEDIA_ROOT, path_utils.get_path_to_reference_file(user.id, reference.id)
    )
    os.makedirs(final_data_path, exist_ok=True)

    ## fasta file
    sz_file_to = os.path.join(
        final_data_path,
        reference.reference_fasta_name,
    )
    cwd = os.getcwd()
    os.chdir(os.path.join(Constants.TEMP_DIRECTORY, Constants.COUNT_DNA_TEMP_DIRECTORY))

    software.dos_2_unix(reference_fasta)
    ## test if bases all lower
    software.fasta_2_upper(reference_fasta)
    utils.copy_file(
        reference_fasta,
        sz_file_to,
    )

    reference.hash_reference_fasta = utils.md5sum(sz_file_to)
    # fill reference_fasta ContentTypeRestrictedFileField
    with open(sz_file_to, "rb") as f:
        reference.reference_fasta.save(os.path.basename(sz_file_to), f, save=True)
    reference.reference_fasta.name = os.path.join(
        path_utils.get_path_to_reference_file(user.id, reference.id),
        reference.reference_fasta_name,
    )

    ###
    ## genbank file
    sz_file_to = os.path.join(
        final_data_path,
        reference.reference_genbank_name,
    )

    utils.move_file(temp_genbank_file, sz_file_to)

    software.dos_2_unix(sz_file_to)
    reference.hash_reference_genbank = utils.md5sum(sz_file_to)
    # fill reference_genbank ContentTypeRestrictedFileField
    with open(sz_file_to, "rb") as f:
        reference.reference_genbank.save(os.path.basename(sz_file_to), f, save=True)

    reference.reference_genbank.name = os.path.join(
        path_utils.get_path_to_reference_file(user.id, reference.id),
        reference.reference_genbank_name,
    )
    reference.save()

    ### create bed and index for genbank
    utils.from_genbank_to_bed(
        sz_file_to, reference.get_reference_bed(TypePath.MEDIA_ROOT)
    )
    software.create_index_files_from_igv_tools(
        reference.get_reference_bed(TypePath.MEDIA_ROOT)
    )

    ### create some gff3  essential to run other tools

    software.run_genbank2gff3(sz_file_to, reference.get_gff3(TypePath.MEDIA_ROOT))
    software.run_genbank2gff3(
        sz_file_to,
        reference.get_gff3_with_gene_annotation(TypePath.MEDIA_ROOT),
        True,
    )
    software.run_genbank2gff3_positions_comulative(
        sz_file_to, reference.get_gff3_comulative_positions(TypePath.MEDIA_ROOT)
    )

    os.chdir(cwd)
    ### save in database the elements and coordinates
    utils.get_elements_from_db(reference, user)
    utils.get_elements_and_cds_from_db(reference, user)

    ## create the index before commit in database, throw exception if something goes wrong
    software.create_fai_fasta(
        os.path.join(
            getattr(settings, "MEDIA_ROOT", None), reference.reference_fasta.name
        )
    )

    ### set specie tag
    software.get_species_tag(reference)

    return True, reference.id


def create_teleflu_igv_report(teleflu_project_pk: int) -> bool:

    teleflu_project = TeleFluProject.objects.get(pk=teleflu_project_pk)
    insaflu_project = teleflu_project.insaflu_project

    ### get reference
    reference = teleflu_project.reference
    if reference is None:
        return False

    reference_file = reference.get_reference_fasta(TypePath.MEDIA_ROOT)

    samples = InsafluProjectSample.objects.filter(project=insaflu_project)
    # samples= [sample.sample for sample in samples]

    sample_dict = {}

    ### get sample files
    # software_names = SoftwareNames()
    default_project_software = DefaultProjectSoftware()

    for sample in samples:
        filename = default_project_software.get_project_sample_mdcg_software_name(
            sample
        )

        # if sample.sample.type_of_fastq == 0:
        #    filename = software_names.get_snippy_name()
        # else:
        #    filename = software_names.get_medaka_name()

        bam_file = sample.get_file_output(
            TypePath.MEDIA_ROOT, FileType.FILE_BAM, filename
        )
        bam_file_index = sample.get_file_output(
            TypePath.MEDIA_ROOT,
            FileType.FILE_BAM_BAI,
            filename,
        )
        vcf_file = sample.get_file_output(
            TypePath.MEDIA_ROOT, FileType.FILE_VCF_GZ, filename
        )

        if bam_file and bam_file_index and os.path.exists(vcf_file):
            sample_dict[sample.sample.pk] = {
                "name": sample.sample.name,
                "bam_file": bam_file,
                "bam_file_index": bam_file_index,
                "vcf_file": vcf_file,
            }

    ### merge vcf files
    televir_bioinf = TelevirBioinf()
    vcf_files = [files["vcf_file"] for sample_pk, files in sample_dict.items()]
    group_vcf = teleflu_project.project_vcf
    stacked_html = teleflu_project.project_igv_report_media

    os.makedirs(teleflu_project.project_vcf_directory, exist_ok=True)

    _ = televir_bioinf.merge_vcf_files(vcf_files, group_vcf)

    try:

        televir_bioinf.create_igv_report(
            reference_file,
            vcf_file=group_vcf,
            tracks=sample_dict,
            output_html=stacked_html,
        )

        return True
    except Exception as e:
        print(e)
        return False



#########################################################################
#########################################################################
########## TELEVIR STACKED IGV REFERENCE MANAGEMENT #####################

def filter_reference_maps_select(
    sample: PIProject_Sample, leaf_id: int, reference: List[str]
) -> Optional[ReferenceMap_Main]:

    ref_maps = ReferenceMap_Main.objects.filter(
        sample=sample,
        run__parameter_set__leaf__pk=leaf_id,
        reference__in=reference,
    )
    
    for ref in ref_maps:

        if not ref.bam_file_path:
            continue
        if not ref.bai_file_path:
            continue

        if os.path.exists(ref.bam_file_path) == False:
            continue

        if os.path.exists(ref.vcf) == False:
            continue

        if os.path.exists(ref.bai_file_path) == False:
            continue

        return ref

    return None


def create_televir_igv_report(teleflu_project_pk: int, leaf_pk: int) -> bool:

    teleflu_project = TeleFluProject.objects.get(pk=teleflu_project_pk)
    try:
        teleflu_mapping = TelefluMapping.objects.get(
            teleflu_project=teleflu_project, leaf__pk=leaf_pk
        )
    except TelefluMapping.DoesNotExist:
        return False
    except TelefluMapping.MultipleObjectsReturned:
        teleflu_mapping = TelefluMapping.objects.filter(
            teleflu_project=teleflu_project, leaf__pk=leaf_pk
        ).first()
    ### get reference
    teleflu_reference = teleflu_project.raw_reference
    if teleflu_reference is None:
        return False

    reference_file = teleflu_reference.file_path

    # televir_reference
    teleflu_refs = teleflu_project.televir_references

    if teleflu_refs is None:
        return False

    accid_list = [ref.accid for ref in teleflu_refs if ref.accid]
    accid_list_simple = [simplify_name(accid) for accid in accid_list]

    # samples
    televir_project_samples = teleflu_mapping.mapped_samples
    sample_dict = {}

    ### get sample files

    for sample in televir_project_samples:

        ref_select = filter_reference_maps_select(sample, leaf_pk, accid_list_simple)

        if ref_select is None:
            continue

        sample_dict[sample.pk] = {
            "name": sample.name,
            "bam_file": ref_select.bam_file_path,
            "bam_file_index": ref_select.bai_file_path,
            "vcf_file": ref_select.vcf,
            "sample": sample,
        }

    ### merge vcf files
    if len(sample_dict) == 0:
        return False
    else:
        os.makedirs(teleflu_mapping.mapping_directory, exist_ok=True)

    televir_bioinf = TelevirBioinf()
    group_vcf = teleflu_mapping.variants_mapping_vcf
    stacked_html = teleflu_mapping.mapping_igv_report

    os.makedirs(teleflu_project.project_vcf_directory, exist_ok=True)

    try:
        _ = televir_bioinf.vcf_from_bam(
            [files["bam_file"] for sample_pk, files in sample_dict.items()],
            reference_file,
            group_vcf,
        )

        for _, sample_info in sample_dict.items():
            teleflu_sample = TeleFluSample.objects.get(
                teleflu_project=teleflu_project,
                televir_sample=sample_info["sample"],
            )

            teleflu_mapping.stacked_samples.add(teleflu_sample)
            teleflu_mapping.save()

    except Exception as e:
        print(e)
        return False

    try:

        televir_bioinf.create_igv_report(
            reference_file,
            vcf_file=group_vcf,
            tracks=sample_dict,
            output_html=stacked_html,
        )

        return True
    except Exception as e:
        print(e)
        return False

        return True
    except Exception as e:
        print(e)
        return False


##### excise map selected
PRIMARY_MAPPED_EXCLUDE = "0x904"  # unmapped | secondary | supplementary
NAME_RE = re.compile(r"[A-Za-z0-9._-]+")


def fasta_lengths(path: str) -> Dict[str, int]:
    """Contig lengths from one streaming pass; sequence is not kept in memory."""
    lengths: Dict[str, int] = {}
    name: Optional[str] = None
    n = 0
    with open_text(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    lengths[name] = n
                name = line[1:].split()[0]
                n = 0
            else:
                n += len(line)
    if name is not None:
        lengths[name] = n
    if not lengths:
        raise ValueError(f"no sequences in {path}")
    return lengths


def read_fasta(path: str) -> Dict[str, str]:
    seqs: Dict[str, str] = {}
    name: Optional[str] = None
    chunks: List[str] = []
    with open_text(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(chunks)
                name = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line)
    if name is not None:
        seqs[name] = "".join(chunks)
    if not seqs:
        raise ValueError(f"no sequences in {path}")
    return seqs


def write_fasta(path: str, records: Iterable[Tuple[str, str]], width: int = 60) -> None:
    with open(path, "w") as fh:
        for name, seq in records:
            fh.write(f">{name}\n")
            for i in range(0, len(seq), width):
                fh.write(seq[i:i + width] + "\n")


def read_group_arg(sample: str) -> str:
    """bwa -R argument (bwa expands the literal \\t escapes)."""
    return f"@RG\\tID:{sample}\\tSM:{sample}\\tPL:ILLUMINA"


class Mapper(ABC):
    """Interface any aligner must implement. Pipeline only talks to this."""

    name: str = "abstract"

    @abstractmethod
    def index(self, ref_fasta: str) -> None:
        """Build the aligner index for ref_fasta."""

    @abstractmethod
    def align(self, ref_fasta: str, reads: List[str], out_bam: str,
              read_group: str, threads: int) -> None:
        """Align reads (1 file = single-end, 2 files = paired) and write a sorted BAM."""


class BwaMemMapper(Mapper):
    name = "bwa-mem"

    def __init__(self):
        televir_constants = Televir_Metadata_Constants()
        self._bwa_bin = televir_constants.get_software_binary("bwa")

    @property
    def bwa_bin(self) -> str:
        return self._bwa_bin

    def index(self, ref_fasta: str) -> None:
        run([self.bwa_bin, "index", ref_fasta])

    def align(self, ref_fasta: str, reads: List[str], out_bam: str,
              read_group: str, threads: int) -> None:
        mem = subprocess.Popen(
            [self.bwa_bin, "mem", "-t", str(threads), "-R", read_group, ref_fasta, *reads],
            stdout=subprocess.PIPE,
        )
        log("run: bwa mem ... " + " ".join(reads))
        sort = subprocess.Popen(
            ["samtools", "sort", "-@", str(threads), "-o", out_bam, "-"],
            stdin=mem.stdout,
        )
        assert mem.stdout is not None
        mem.stdout.close()
        sort_rc = sort.wait()
        mem_rc = mem.wait()
        if mem_rc != 0 or sort_rc != 0:
            raise RuntimeError(f"alignment failed (bwa rc={mem_rc}, sort rc={sort_rc})")

    def align_ont(self, ref_fasta: str, reads: List[str], out_bam: str,
              read_group: str, threads: int) -> None:
        self.align(ref_fasta, reads, out_bam, read_group, threads)  # BWA-MEM does not have a specific ONT mode

class Minimap2Mapper(Mapper):
    name = "minimap2"

    def __init__(self):
        televir_constants = Televir_Metadata_Constants()
        self._minimap2_bin = televir_constants.get_software_binary("minimap2")

    @property
    def minimap2_bin(self) -> str:
        return self._minimap2_bin

    def index(self, ref_fasta: str) -> None:
        # minimap2 does not require a separate indexing step
        pass

    def align(self, ref_fasta: str, reads: List[str], out_bam: str,
              read_group: str, threads: int) -> None:
        mm2 = subprocess.Popen(
            [self.minimap2_bin, "-t", str(threads), "-a", "-R", read_group, ref_fasta, *reads],
            stdout=subprocess.PIPE,
        )
        log("run: minimap2 ... " + " ".join(reads))
        sort = subprocess.Popen(
            ["samtools", "sort", "-@", str(threads), "-o", out_bam, "-"],
            stdin=mm2.stdout,
        )
        assert mm2.stdout is not None
        mm2.stdout.close()
        sort_rc = sort.wait()
        mm2_rc = mm2.wait()
        if mm2_rc != 0 or sort_rc != 0:
            raise RuntimeError(f"alignment failed (minimap2 rc={mm2_rc}, sort rc={sort_rc})")

    def align_ont(self, ref_fasta: str, reads: List[str], out_bam: str,
              read_group: str, threads: int) -> None:
        mm2 = subprocess.Popen(
            [self.minimap2_bin, "-t", str(threads), "-a", "-x", "map-ont", "-R", read_group, ref_fasta, *reads],
            stdout=subprocess.PIPE,
        )
        log("run: minimap2 ... " + " ".join(reads))
        sort = subprocess.Popen(
            ["samtools", "sort", "-@", str(threads), "-o", out_bam, "-"],
            stdin=mm2.stdout,
        )
        assert mm2.stdout is not None
        mm2.stdout.close()
        sort_rc = sort.wait()
        mm2_rc = mm2.wait()
        if mm2_rc != 0 or sort_rc != 0:
            raise RuntimeError(f"alignment failed (minimap2 rc={mm2_rc}, sort rc={sort_rc})")


class Bowtie2Mapper(Mapper):
    name = "bowtie2"

    def __init__(self):
        televir_constants = Televir_Metadata_Constants()
        self._bowtie2_bin_dir = televir_constants.get_software_bin_directory("bowtie2")

    @property
    def bowtie2_bin(self) -> str:
        return os.path.join(self._bowtie2_bin_dir, "bowtie2")
    
    @property
    def bowtie2_build_bin(self) -> str:
        return os.path.join(self._bowtie2_bin_dir, "bowtie2-build")

    def index(self, ref_fasta: str) -> None:
        run([self.bowtie2_build_bin, ref_fasta, ref_fasta])

    def align(self, ref_fasta: str, reads: List[str], out_bam: str,
              read_group: str, threads: int) -> None:
        bt2 = subprocess.Popen(
            [self.bowtie2_bin, "-p", str(threads), "-x", ref_fasta, "-1", reads[0], "-2", reads[1], "--rg-id", read_group],
            stdout=subprocess.PIPE,
        )
        log("run: bowtie2 ... " + " ".join(reads))
        sort = subprocess.Popen(
            ["samtools", "sort", "-@", str(threads), "-o", out_bam, "-"],
            stdin=bt2.stdout,
        )
        assert bt2.stdout is not None
        bt2.stdout.close()
        sort_rc = sort.wait()
        bt2_rc = bt2.wait()
        if bt2_rc != 0 or sort_rc != 0:
            raise RuntimeError(f"alignment failed (bowtie2 rc={bt2_rc}, sort rc={sort_rc})")

    def align_ont(self, ref_fasta: str, reads: List[str], out_bam: str,
              read_group: str, threads: int) -> None:
        self.align(ref_fasta, reads, out_bam, read_group, threads)  # Bowtie2 does not have a specific ONT mode

def bam_depth_rows(bam: str, keep: Optional[Set[str]] = None) -> Iterator[Tuple[str, int, int]]:
    """Yield (contig, 1-based pos, depth) for positions with depth > 0, streamed.

    If `keep` is given, only contigs in that set are yielded.
    """
    proc = subprocess.Popen(["samtools", "depth", bam], stdout=subprocess.PIPE, text=True)
    assert proc.stdout is not None
    for line in proc.stdout:
        contig, pos, depth = line.rstrip("\n").split("\t")
        if keep is not None and contig not in keep:
            continue
        yield contig, int(pos), int(depth)
    if proc.wait() != 0:
        raise RuntimeError("samtools depth failed")


def covered_runs(rows: Iterable[Tuple[str, int, int]], min_depth: int) -> List[Tuple[str, int, int]]:
    """Collapse per-base depth into contiguous (contig, start, end) runs, 1-based inclusive."""
    runs: List[List] = []
    cur: Optional[List] = None
    for contig, pos, depth in rows:
        if depth < min_depth:
            continue
        if cur is not None and cur[0] == contig and pos == cur[2] + 1:
            cur[2] = pos
        else:
            if cur is not None:
                runs.append(cur)
            cur = [contig, pos, pos]
    if cur is not None:
        runs.append(cur)
    return [(c, s, e) for c, s, e in runs]


def pad_and_merge(runs: List[Tuple[str, int, int]], lengths: Dict[str, int],
                  flank: int) -> List[Tuple[str, int, int]]:
    """Pad runs by `flank`, clamp to contig bounds, merge overlapping or adjacent intervals.

    Runs from several samples can be passed together; the result is their union.
    Only contigs present in `lengths` are emitted, in that order.
    """
    by_contig: Dict[str, List[Tuple[int, int]]] = {}
    for contig, s, e in runs:
        by_contig.setdefault(contig, []).append((max(1, s - flank), min(lengths[contig], e + flank)))
    out: List[Tuple[str, int, int]] = []
    for contig in lengths:  # keep reference order
        merged: List[List[int]] = []
        for s, e in sorted(by_contig.get(contig, [])):
            if merged and s <= merged[-1][1] + 1:
                merged[-1][1] = max(merged[-1][1], e)
            else:
                merged.append([s, e])
        out.extend((contig, s, e) for s, e in merged)
    return out

def write_bed(path: str, intervals: List[Tuple[str, int, int]], spacer: int = 0) -> None:
    """Coordinate map from subset to original reference, one line per interval.

    Columns (0-based, half-open): subset contig, subset start, subset end,
    original contig, original start, original end. Subset contigs are the original
    contig names; each contig's intervals are concatenated in the order given here,
    with `spacer` N bases between consecutive intervals (not counted in any row).
    """
    with open(path, "w") as fh:
        fh.write("#subset_contig\tsubset_start\tsubset_end\torig_contig\torig_start\torig_end\n")
        for contig, ivs in group_by_contig(intervals):
            offset = 0
            for i, (s, e) in enumerate(ivs):
                if i > 0:
                    offset += max(spacer, 0)
                length = e - s + 1
                fh.write(f"{contig}\t{offset}\t{offset + length}\t{contig}\t{s - 1}\t{e}\n")
                offset += length


def write_empty_bam(out_bam: str, fai: str, read_group: str) -> None:
    """Write a header-only, coordinate-sorted BAM with @SQ lines from a .fai file."""
    lines = ["@HD\tVN:1.6\tSO:coordinate"]
    with open(fai) as fh:
        for line in fh:
            fields = line.rstrip("\n").split("\t")
            lines.append(f"@SQ\tSN:{fields[0]}\tLN:{fields[1]}")
    lines.append(read_group.replace("\\t", "\t"))
    log(f"writing empty BAM: {out_bam}")
    subprocess.run(["samtools", "view", "-b", "-o", out_bam, "-"],
                   input="\n".join(lines) + "\n", text=True, check=True)
# ---------------------------------------------------------------- utilities


def log(msg: str) -> None:
    print(f"[extract_remap] {msg}", file=sys.stderr)


def run(cmd: List[str]) -> None:
    log("run: " + " ".join(cmd))
    subprocess.run(cmd, check=True)


def open_text(path: str):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path, "r")


def read_name(header: str) -> str:
    """Normalise a FASTQ header or BAM QNAME to a shared read name."""
    name = header.lstrip("@>").split()[0]
    if name.endswith("/1") or name.endswith("/2"):
        name = name[:-2]
    return name


def filter_fastq(src: str, dst: str, keep: Set[str]) -> int:
    """Write records whose name is in `keep`. Pairs share names, so both mates are kept."""
    kept = 0
    with open_text(src) as fin, gzip.open(dst, "wt") as fout:
        while True:
            rec = [fin.readline() for _ in range(4)]
            if not rec[0]:
                break
            if any(not line for line in rec):
                raise ValueError(f"truncated FASTQ record in {src}")
            if read_name(rec[0]) in keep:
                fout.writelines(rec)
                kept += 1
    return kept

def samtools_faidx(fasta: str) -> None:
    run(["samtools", "faidx", fasta])


def samtools_index(bam: str) -> None:
    run(["samtools", "index", bam])






@dataclass
class Sample:
    name: str
    r1: str
    r2: Optional[str]
    bam: Optional[str]

    @property
    def reads(self) -> List[str]:
        return [self.r1, self.r2] if self.r2 else [self.r1]

    @property
    def paired(self) -> bool:
        return self.r2 is not None
    
def bam_primary_mapped(bam: str) -> Tuple[Set[str], Set[str]]:
    """Return (read names, contigs) over primary mapped records of a BAM."""
    proc = subprocess.Popen(
        ["samtools", "view", "-F", PRIMARY_MAPPED_EXCLUDE, bam],
        stdout=subprocess.PIPE, text=True,
    )
    names: Set[str] = set()
    contigs: Set[str] = set()
    assert proc.stdout is not None
    for line in proc.stdout:
        fields = line.split("\t", 3)
        names.add(read_name(fields[0]))
        contigs.add(fields[2])
    if proc.wait() != 0:
        raise RuntimeError("samtools view failed")
    return names, contigs

def _wrap_write(fh, seq: str, col: int, width: int) -> int:
    """Write seq wrapped at `width`, continuing from column `col`. Returns new column."""
    i = 0
    while i < len(seq):
        piece = seq[i:i + (width - col)]
        fh.write(piece)
        i += len(piece)
        col += len(piece)
        if col == width:
            fh.write("\n")
            col = 0
    return col

def group_by_contig(intervals: List[Tuple[str, int, int]]) -> List[Tuple[str, List[Tuple[int, int]]]]:
    """[(contig, s, e)] in reference order -> [(contig, [(s, e), ...])], one entry per contig."""
    groups: List[Tuple[str, List[Tuple[int, int]]]] = []
    for c, s, e in intervals:
        if groups and groups[-1][0] == c:
            groups[-1][1].append((s, e))
        else:
            groups.append((c, [(s, e)]))
    return groups


def spacer_sequence(spacer: int, first: bool) -> str:
    """N run placed between two joined intervals; empty for the first interval or spacer 0."""
    return "" if first or spacer <= 0 else "N" * spacer

def subset_sequence(seq: str, ivs: List[Tuple[int, int]], spacer: int) -> str:
    """Concatenate 1-based inclusive intervals of `seq`, with N spacers between them."""
    parts: List[str] = []
    for i, (s, e) in enumerate(ivs):
        parts.append(spacer_sequence(spacer, i == 0))
        parts.append(seq[s - 1:e])
    return "".join(parts)


def extract_intervals(ref_path: str, intervals: List[Tuple[str, int, int]], out_fa: str,
                      width: int = 60, spacer: int = 0) -> None:
    """Stream the reference once and write one record per contig.

    Each contig's covered intervals (1-based, inclusive) are concatenated, in order,
    into a single record named after the original contig. With spacer > 0, a run of
    `spacer` N bases is inserted between consecutive intervals of the same contig.
    `intervals` must be in reference order, which pad_and_merge guarantees.
    """
    idx = 0
    n = len(intervals)
    cur: Optional[str] = None
    pos = 0          # 1-based position of the last base consumed on `cur`
    col = 0          # output column for wrapping
    active = False   # current contig has pending intervals
    begun = -1       # index of the interval whose start (and spacer) was already written
    emitted = False  # current contig already has at least one interval written
    with open_text(ref_path) as fin, open(out_fa, "w") as fout:
        for raw in fin:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if active and col:
                    fout.write("\n")
                cur = line[1:].split()[0]
                pos = 0
                col = 0
                emitted = False
                active = idx < n and intervals[idx][0] == cur
                if active:
                    fout.write(f">{cur}\n")
                continue
            if not active:
                continue
            L = len(line)
            while idx < n and intervals[idx][0] == cur:
                _, s, e = intervals[idx]
                if s > pos + L:
                    break  # starts on a later line
                if begun != idx:
                    gap = spacer_sequence(spacer, not emitted)
                    if gap:
                        col = _wrap_write(fout, gap, col, width)
                    begun = idx
                    emitted = True
                lo = max(s, pos + 1)
                hi = min(e, pos + L)
                col = _wrap_write(fout, line[lo - pos - 1:hi - pos], col, width)
                if e <= pos + L:  # interval ends on this line
                    idx += 1
                else:
                    break  # continues on the next line
            pos += L
            if idx < n and intervals[idx][0] != cur:  # this contig is finished
                if col:
                    fout.write("\n")
                col = 0
                active = False
        if active and col:
            fout.write("\n")
            



def create_televir_excized_igv_report(teleflu_project_pk: int, leaf_pk: int) -> bool:

    teleflu_project = TeleFluProject.objects.get(pk=teleflu_project_pk)
    try:
        teleflu_mapping = TelefluMapping.objects.get(
            teleflu_project=teleflu_project, leaf__pk=leaf_pk
        )
    except TelefluMapping.DoesNotExist:
        return False
    except TelefluMapping.MultipleObjectsReturned:
        teleflu_mapping = TelefluMapping.objects.filter(
            teleflu_project=teleflu_project, leaf__pk=leaf_pk
        ).first()
    ### get reference
    teleflu_reference = teleflu_project.raw_reference

    if teleflu_reference is None or teleflu_mapping is None:
        return False
    
    if teleflu_mapping.leaf is None:
        return False

    # televir_reference
    teleflu_refs = teleflu_project.televir_references

    if teleflu_refs is None:
        return False

    accid_list = [ref.accid for ref in teleflu_refs if ref.accid]
    accid_list_simple = [simplify_name(accid) for accid in accid_list]

    # samples
    televir_project_samples = teleflu_mapping.mapped_samples
    sample_dict = {}

    ### get sample files
    from pathogen_identification.models import ParameterSet
    from pathogen_identification.utilities.utilities_views import \
        SampleReadsRetrieve

    for sample in televir_project_samples:

        ref_select = filter_reference_maps_select(sample, leaf_pk, accid_list_simple)
        sample_reads_retrieve = SampleReadsRetrieve(sample.sample)
        parameter_set = parameter_set = ParameterSet.objects.get(leaf__pk = leaf_pk, sample=sample)
        processed_sample_reads = sample_reads_retrieve.parameter_set_processed_reads(parameter_set)
        if len(processed_sample_reads) > 0:
            processed_sample_reads = processed_sample_reads[0]
            reads1 = str(processed_sample_reads.processed_path_r1)
            reads2 = processed_sample_reads.processed_path_r2
        
        else:
            reads1 = str(sample.sample.path_name_1)
            from django.conf import settings

            reads1 = settings.MEDIA_ROOT + "/" + reads1
            reads2 = str(sample.sample.path_name_2)
            reads2 = settings.MEDIA_ROOT + "/" + reads2

        if ref_select is None:
            continue

        sample_dict[sample.pk] = {
            "name": sample.name,
            "bam_file": ref_select.bam_file_path,
            "bam_file_index": ref_select.bai_file_path,
            "vcf_file": ref_select.vcf,
            "technology": sample.technology,
            "sample": Sample(name=str(sample.name), r1=reads1, r2=reads2, bam=ref_select.bam_file_path),
        }

    ### merge vcf files
    if len(sample_dict) == 0:
        return False
    
    if teleflu_mapping.mapping_directory is None:
        return False
    
    os.makedirs(teleflu_mapping.excise_directory, exist_ok=True)

    utils_manager = Utils_Manager()
    params_df = utils_manager.get_leaf_parameters(teleflu_mapping.leaf)
    node_info = teleflu_node_info(params_df, teleflu_mapping.leaf)
    reference_file = teleflu_reference.file_path
    if reference_file is None:
        return False
    if not os.path.exists(reference_file):
        return False
    
    from settings.constants_settings import ConstantsSettings as CS
    mapping_software = node_info.get(CS.PIPELINE_NAME_remapping, {}).get("command_dict", {})
    for software_name, software_parameters in mapping_software.items():
        if software_name == "bwa" or software_name == "bwa-mem":
            mapper = BwaMemMapper()
            break
        elif software_name == "minimap2":
            mapper = Minimap2Mapper()
            break
        elif software_name == "bowtie2":
            mapper = Bowtie2Mapper()
            break
    else:
        mapper = BwaMemMapper()  # default

    # 
    utils: Utils = Utils()
    outdir_job = utils.get_temp_dir()
    stream_threshold = 100  # MB
    ### Begin excise

    ref_mb = os.path.getsize(reference_file) / (1024 * 1024)
    streaming = ref_mb > stream_threshold
    if streaming:
        lengths = fasta_lengths(reference_file)
        ref = None
        log(f"reference {ref_mb:.1f} MB > threshold: streaming mode")
    else:
        ref = read_fasta(reference_file)
        lengths = {name: len(seq) for name, seq in ref.items()}
        log(f"reference {ref_mb:.1f} MB <= threshold: in-memory mode")

    # 1. coverage BAM per sample: given, or first-pass mapping to the full reference
    if any(s.get("bam_file") is None for s in sample_dict.values()):
        log("samples without bam: mapping them to the full reference first")
        mapper.index(reference_file)
    
    sample_bams: Dict[str, str] = {}
    for s in sample_dict.values():
        sample = s["sample"]
        sdir = os.path.join(outdir_job, sample.name)
        os.makedirs(sdir, exist_ok=True)
        if sample.bam is not None:
            sample_bams[sample.name] = sample.bam
            log(f"{sample.name}: coverage source {sample.bam}")
        else:
            bam = os.path.join(sdir, "first_pass.bam")
            if s.get("technology") == "ONT":
                mapper.align_ont(reference_file, sample.reads, bam, read_group_arg(sample.name), 4)
            else:
                mapper.align(reference_file, sample.reads, bam, read_group_arg(sample.name), 4)
            samtools_index(bam)
            sample_bams[sample.name] = bam
            log(f"{sample.name}: first-pass mapping -> {bam}")

    # 2. originally mapped reads and contigs per sample
    mapped: Dict[str, Set[str]] = {}
    kept: Set[str] = set()
    for sample in sample_dict.values():
        s = sample["sample"]
        names, contigs = bam_primary_mapped(sample_bams[s.name])
        mapped[s.name] = names
        kept |= contigs
        log(f"{s.name}: {len(names)} originally mapped reads on {len(contigs)} contigs")
    if not kept:
        raise SystemExit("no sample has primary mapped reads; nothing to do")
    unknown = sorted(c for c in kept if c not in lengths)
    if unknown:
        raise SystemExit(f"BAM contigs not found in reference: {', '.join(unknown[:5])}")
    kept_order = [c for c in lengths if c in kept]
    contigs_file = os.path.join(outdir_job, "contigs_kept.txt")
    with open(contigs_file, "w") as fh:
        fh.write("".join(f"{c}\n" for c in kept_order))
    log(f"contigs kept (mapped by at least one sample): {len(kept_order)} -> {contigs_file}")

    # 3. covered positions per sample (min-depth per sample), unioned on kept contigs
    runs: List[Tuple[str, int, int]] = []
    for sample in sample_dict.values():
        s = sample["sample"]
        sample_runs = covered_runs(bam_depth_rows(sample_bams[s.name], kept), min_depth)
        log(f"{s.name}: {len(sample_runs)} covered runs on kept contigs")
        runs.extend(sample_runs)
    intervals = pad_and_merge(runs, {c: lengths[c] for c in kept_order}, flank)
    if not intervals:
        raise SystemExit("no covered positions; nothing to extract")
    total_bp = sum(e - s + 1 for _, s, e in intervals)
    log(f"union intervals (padded, merged): {len(intervals)}, {total_bp} bp")

    # 4. subset reference, one for all samples
    bed = os.path.join(outdir_job, "coverage_intervals.bed")
    write_bed(bed, intervals, spacer)
    subset_fa = os.path.join(outdir_job, "subset_ref.fa")
    if streaming:
        extract_intervals(reference_file, intervals, subset_fa, spacer=spacer)
    else:
        write_fasta(subset_fa, ((c, subset_sequence(ref[c], ivs, spacer))
                                for c, ivs in group_by_contig(intervals)))
    samtools_faidx(subset_fa)
    mapper.index(subset_fa)

    # 5. remap each sample's originally mapped reads to the subset reference
    for sample in sample_dict.values():
        s = sample["sample"]
        sdir = os.path.join(outdir_job, s.name)
        if s.paired:
            out_reads = [os.path.join(sdir, f"reads_subset_R{i}.fastq.gz") for i in (1, 2)]
        else:
            out_reads = [os.path.join(sdir, "reads_subset.fastq.gz")]
        n_kept = 0
        for src, dst in zip(s.reads, out_reads):
            n = filter_fastq(src, dst, mapped[s.name])
            log(f"{s.name}: filtered {src} -> {dst}: {n} records")
            n_kept = n
        out_bam = os.path.join(sdir, "remapped.sorted.bam")
        if n_kept == 0:
            log(f"{s.name}: no reads to remap; writing empty BAM")
            write_empty_bam(out_bam, subset_fa + ".fai", read_group_arg(s.name))
        else:
            mapper.align(subset_fa, out_reads, out_bam, read_group_arg(s.name), 4)
        samtools_index(out_bam)

    log(f"done: {outdir_job} ({len(sample_dict)} sample(s), subset {subset_fa})")

    # 6. remove teleflu_mapping.excise_directory if exists and replace with outdir_job
    if os.path.exists(teleflu_mapping.excise_directory):
        shutil.rmtree(teleflu_mapping.excise_directory)
    shutil.move(outdir_job, teleflu_mapping.excise_directory)

    log(f"excise directory created: {teleflu_mapping.excise_directory}")

