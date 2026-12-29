import logging
import os
from abc import ABC

import networkx as nx
import pandas as pd

logger = logging.getLogger(__name__)


class ClassifierOutputProcesseor(ABC):

    def __init__(self, class_output_path):
        self.output_path = class_output_path
        self.final_report: pd.DataFrame = pd.DataFrame(columns=["description", "taxID"])

    @classmethod
    def from_file(cls, class_output_path):
        pass

    @classmethod
    def process(self):
        pass

    def prep_final_report(self):
        self.final_report = self.final_report.drop_duplicates(subset=["description"])
        self.final_report["description"] = (
            self.final_report["description"].str.replace(" ", "_").str.lower()
        )
        return self

    def save(self, output_path):

        self.final_report.to_csv(output_path, sep="\t", index=False)


class CentrifugeOutputProcessor(ClassifierOutputProcesseor):

    def __init__(self, class_output_path, nuniq_threshold: int = 1):
        super().__init__(class_output_path)
        self.nuniq_threshold = nuniq_threshold

    def from_file(self):
        centrifuge_report = pd.read_csv(self.output_path, sep="\t")
        self.report = centrifuge_report
        return self

    def process(self):
        self.report = self.report[self.report["taxRank"] == "species"]
        self.report.sort_values("numUniqueReads", ascending=False, inplace=True)
        self.report = self.report[
            self.report["numUniqueReads"] >= self.nuniq_threshold
        ].reset_index(drop=True)
        self.final_report = self.report.rename(
            columns={
                "name": "description",
                "taxID": "taxid",
                "numUniqueReads": "counts",
            }
        )
        # self.final_report = self.report[["name", "taxID"]].rename(
        #    columns={"name": "description"}
        # )
        return self


class EsVirituOutputProcessor(ClassifierOutputProcesseor):
    """Convert EsViritu detected_virus.info.tsv into INSaFLU taxid/count rows."""

    def __init__(self, class_output_path, db_metadata_path=None):
        """
        intent: Configure parsing of an EsViritu detection table with optional database taxonomy metadata.
        constraints: class_output_path is the EsViritu detected_virus.info.tsv path; db_metadata_path must point to virus_pathogen_database.all_metadata.tsv when available.
        side-effects: none (pure).
        """
        super().__init__(class_output_path)
        self.db_metadata_path = db_metadata_path
        self.report = pd.DataFrame()

    def from_file(self):
        """
        intent: Load the EsViritu per-accession detection report.
        constraints: input must be tab-separated with Accession and read_count columns.
        side-effects: reads class_output_path from disk.
        """
        self.report = pd.read_csv(
            self.output_path,
            sep="\t",
            dtype={"Accession": str},
        )
        return self

    def process(self):
        """
        intent: Map EsViritu accessions to NCBI taxids and aggregate read counts per taxid.
        constraints: falls back to accession/count rows if database metadata is missing; drops rows without a valid taxid when metadata is available.
        side-effects: reads db_metadata_path from disk when present.
        """
        if self.report.empty or not {"Accession", "read_count"}.issubset(
            self.report.columns
        ):
            if not self.report.empty:
                logger.warning(
                    "EsViritu report missing required Accession/read_count columns"
                )
            self.final_report = pd.DataFrame(columns=["taxid", "acc", "counts"])
            return self

        counts = (
            self.report.groupby("Accession", as_index=False)["read_count"]
            .sum()
            .rename(columns={"Accession": "acc", "read_count": "counts"})
        )

        if self.db_metadata_path and os.path.isfile(self.db_metadata_path):
            try:
                metadata = pd.read_csv(
                    self.db_metadata_path,
                    sep="\t",
                    usecols=["Accession", "TaxID"],
                    dtype={"Accession": str, "TaxID": str},
                )
            except (ValueError, KeyError, OSError) as exc:
                logger.warning(
                    "Could not read EsViritu metadata %s: %s",
                    self.db_metadata_path,
                    exc,
                )
                self.final_report = counts[["acc", "counts"]]
                return self

            metadata = metadata.dropna(subset=["Accession", "TaxID"])
            metadata = metadata.drop_duplicates(subset=["Accession"])
            grouped = counts.merge(
                metadata, left_on="acc", right_on="Accession", how="left"
            )
            unmatched = grouped["TaxID"].isna()
            if unmatched.any():
                logger.warning(
                    "EsViritu accessions without metadata TaxID: %s",
                    grouped.loc[unmatched, "acc"].unique().tolist(),
                )
            grouped = grouped.dropna(subset=["TaxID"]).copy()
            grouped["taxid"] = grouped["TaxID"].astype(str).str.strip()
            invalid = ~grouped["taxid"].str.fullmatch(r"[1-9]\d*")
            if invalid.any():
                logger.warning(
                    "Dropping EsViritu rows with non-numeric TaxID: %s",
                    grouped.loc[invalid, "taxid"].unique().tolist(),
                )
            grouped = grouped[~invalid]
            if grouped.empty:
                logger.warning("No EsViritu detections mapped to a valid TaxID")
                self.final_report = pd.DataFrame(columns=["taxid", "acc", "counts"])
                return self
            self.final_report = (
                grouped.groupby("taxid", as_index=False)
                .agg({"counts": "sum", "acc": "first"})
            )
            self.final_report = self.final_report[["taxid", "acc", "counts"]]
            return self

        if self.db_metadata_path:
            logger.warning(
                "EsViritu metadata file not found: %s; falling back to accession/count rows",
                self.db_metadata_path,
            )
        self.final_report = counts[["acc", "counts"]]
        return self


def count_prefix_spaces(s):
    return len(s) - len(s.lstrip())


class KrakenOutputProcessor(ClassifierOutputProcesseor):

    def __init__(self, class_output_path, min_perc_reads: float = 5):
        super().__init__(class_output_path)
        self.min_perc_reads = min_perc_reads

    def from_file(self):

        kraken_report = pd.read_csv(self.output_path, sep="\t")
        kraken_report.columns = [
            "PercReads",
            "NumReadsRoot",
            "Nreads",
            "RankCode",
            "taxID",
            "name",
        ]
        kraken_report["prefix_spaces"] = kraken_report["name"].apply(
            count_prefix_spaces
        )

        nodes, edges = self.kraken_report_to_tree(kraken_report)
        self.nodes_dict = {node[0]: node for node in nodes}

        self.edges = edges
        self.report = kraken_report
        self.nodes = nodes

        return self

    def get_node_info(self, node):

        return self.nodes_dict[node]

    def process(self):
        leaves_simple = self.get_simplified_leaves(self.nodes, self.edges)
        leaves_simple = {
            self.get_node_info(parent): [self.get_node_info(leaf) for leaf in leaves]
            for parent, leaves in leaves_simple.items()
        }
        leaves_summary = self.summarize_leaves(leaves_simple)
        leaves_summary = leaves_summary[leaves_summary["Nreads"] > self.min_perc_reads]
        self.final_report = leaves_summary.rename(
            columns={
                "name": "description",
                "taxID": "taxid",
                "perc_reads": "PercReads",
                "Nreads": "counts",
            }
        )
        # self.final_report = self.final_report[["description", "taxID",

        return self

    @staticmethod
    def kraken_report_to_tree(report):
        taxid_dict = {}
        nodes_list = []
        edges_dict = {}
        edges = []

        for _, row in report.iterrows():
            name = row["name"].strip()
            tax_id = row["taxID"]
            prefix_spaces = count_prefix_spaces(row["name"])
            perc_reads = row["PercReads"]
            tax_rank = row["RankCode"]
            nreads = row["Nreads"]

            nodes_list.append(
                (tax_id, name, prefix_spaces, perc_reads, tax_rank, nreads)
            )
            taxid_dict[tax_id] = (name, prefix_spaces, perc_reads, tax_rank, nreads)

            # find parent node
            parent_node = None
            if prefix_spaces > 0:

                i = len(nodes_list) - 1
                while i > 0 and nodes_list[i][2] >= prefix_spaces:
                    i -= 1
                if i >= 0:
                    parent_node = nodes_list[i]

            if parent_node:
                parent_tax_id = parent_node[0]
                if parent_tax_id not in edges_dict:
                    edges_dict[parent_tax_id] = []
                edges_dict[parent_tax_id].append(tax_id)
                edges.append((parent_tax_id, tax_id))

        return nodes_list, edges

    @staticmethod
    def get_leaves(nodes, edges):
        G = nx.DiGraph()
        G.add_edges_from(edges)
        leaves = []
        for node in nodes:
            if G.out_degree(node[0]) == 0:
                leaves.append(node[0])
        return leaves

    @staticmethod
    def get_leaf_parents(nodes, edges):
        G = nx.DiGraph()
        G.add_edges_from(edges)
        leaf_parents = {}
        for node in nodes:
            if G.out_degree(node[0]) == 0:
                parent = list(G.predecessors(node[0]))
                if parent:
                    leaf_parents[node] = parent
        return leaf_parents

    def get_simplified_leaves(self, nodes, edges):
        """
        returns dict of {parent: [leaves]}
        """
        G = nx.DiGraph()
        G.add_edges_from(edges)
        ## starting from leaves:
        # - if leaf rank does not contain 'S', keep leaf.
        # - if leaf rank contains 'S', move up the until we find a parent without 'S' in its rank, keep the one before it.
        simplified_leaves = {}
        for node in nodes:
            if G.out_degree(node[0]) == 0:
                leaf = node[0]
                parent = list(G.predecessors(leaf))
                parent_detail = self.get_node_info(parent[0]) if parent else None
                while parent and "S" in parent_detail[4]:
                    leaf = parent[0]
                    parent = list(G.predecessors(leaf))
                    parent_detail = self.get_node_info(parent[0]) if parent else None
                if parent:
                    parent = parent[0]
                    if parent not in simplified_leaves:
                        simplified_leaves[parent] = []
                    simplified_leaves[parent].append(leaf)
        return simplified_leaves

    @staticmethod
    def summarize_leaves(leaves_simple) -> pd.DataFrame:
        """
        for each parent:
        if parent is species, return parent, else, return leaf with highest numUniqueReads
        """
        summary = []
        for parent, leaves in leaves_simple.items():
            if "S" in parent[4]:
                summary.append(parent)
            else:
                # find leaf with highest numUniqueReads
                best_leaf = max(leaves, key=lambda x: x[3])
                summary.append(best_leaf)
        return pd.DataFrame(
            summary,
            columns=[
                "taxID",
                "description",
                "prefix_spaces",
                "perc_reads",
                "rank_code",
                "Nreads",
            ],
        )
