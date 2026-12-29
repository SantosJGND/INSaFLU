"""Unit tests for EsViritu report parsing."""

import pandas as pd

from pathogen_identification.data_classes import IntermediateFiles
from pathogen_identification.utilities.classifier_processor import (
    EsVirituOutputProcessor,
)


def write_text(path, content):
    with open(path, "w") as handle:
        handle.write(content)
    return str(path)


def test_esviritu_processor_joins_taxids_and_sums_counts(tmp_path):
    report = write_text(
        tmp_path / "sample.detected_virus.info.tsv",
        "Accession\tread_count\tName\n"
        "NC_1.1\t4\tVirus A\n"
        "NC_2.1\t6\tVirus A\n"
        "NC_3.1\t2\tVirus B\n",
    )
    metadata = write_text(
        tmp_path / "virus_pathogen_database.all_metadata.tsv",
        "Accession\tTaxID\tName\n"
        "NC_1.1\t11320\tVirus A\n"
        "NC_2.1\t11320\tVirus A\n"
        "NC_3.1\t562\tVirus B\n",
    )

    report_df = (
        EsVirituOutputProcessor(report, db_metadata_path=metadata)
        .from_file()
        .process()
        .final_report
    )

    assert report_df.to_dict("records") == [
        {"taxid": "11320", "acc": "NC_1.1", "counts": 10},
        {"taxid": "562", "acc": "NC_3.1", "counts": 2},
    ]


def test_esviritu_processor_falls_back_to_accession_counts(tmp_path):
    report = write_text(
        tmp_path / "sample.detected_virus.info.tsv",
        "Accession\tread_count\nNC_1.1\t4\nNC_1.1\t6\n",
    )

    report_df = (
        EsVirituOutputProcessor(report, db_metadata_path=str(tmp_path / "missing.tsv"))
        .from_file()
        .process()
        .final_report
    )

    assert report_df.to_dict("records") == [{"acc": "NC_1.1", "counts": 10}]


def test_esviritu_processor_empty_report(tmp_path):
    report = write_text(
        tmp_path / "sample.detected_virus.info.tsv",
        "Accession\tread_count\n",
    )

    report_df = EsVirituOutputProcessor(report).from_file().process().final_report

    assert report_df.empty
    assert list(report_df.columns) == ["taxid", "acc", "counts"]


def test_esviritu_processor_drops_missing_taxids(tmp_path):
    report = write_text(
        tmp_path / "sample.detected_virus.info.tsv",
        "Accession\tread_count\nNC_1.1\t4\nNC_2.1\t6\n",
    )
    metadata = write_text(
        tmp_path / "virus_pathogen_database.all_metadata.tsv",
        "Accession\tTaxID\nNC_1.1\t11320\n",
    )

    report_df = (
        EsVirituOutputProcessor(report, db_metadata_path=metadata)
        .from_file()
        .process()
        .final_report
    )

    assert isinstance(report_df, pd.DataFrame)
    assert report_df.to_dict("records") == [
        {"taxid": "11320", "acc": "NC_1.1", "counts": 4}
    ]


def test_esviritu_processor_drops_non_numeric_taxids(tmp_path):
    report = write_text(
        tmp_path / "sample.detected_virus.info.tsv",
        "Accession\tread_count\nNC_1.1\t4\nNC_2.1\t6\n",
    )
    metadata = write_text(
        tmp_path / "virus_pathogen_database.all_metadata.tsv",
        "Accession\tTaxID\nNC_1.1\t11320\nNC_2.1\tNA\n",
    )

    report_df = (
        EsVirituOutputProcessor(report, db_metadata_path=metadata)
        .from_file()
        .process()
        .final_report
    )

    assert report_df.to_dict("records") == [
        {"taxid": "11320", "acc": "NC_1.1", "counts": 4}
    ]


def test_intermediate_files_includes_classifier_outputs():
    files = IntermediateFiles(
        read_classification_report="/tmp/rclass.tsv",
        contig_classification_report=None,
        remap_main_report="/tmp/remap.tsv",
        database_matches="/tmp/db.tsv",
        classifier_output_files=["/tmp/esviritu.detected_virus.info.tsv", "/tmp/esviritu.html"],
    )

    assert "/tmp/esviritu.detected_virus.info.tsv" in files.files
    assert "/tmp/esviritu.html" in files.files
