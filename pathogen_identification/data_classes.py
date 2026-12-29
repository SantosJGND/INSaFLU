from dataclasses import dataclass
from typing import Optional


@dataclass(frozen=True)
class IntermediateFiles:
    read_classification_report: Optional[str]
    contig_classification_report: Optional[str]
    remap_main_report: Optional[str]
    database_matches: str
    classifier_output_files: Optional[list] = None

    @property
    def files(self):

        files = [
            self.read_classification_report,
            self.contig_classification_report,
            self.remap_main_report,
            self.database_matches,
        ]
        files.extend(self.classifier_output_files or [])
        return [f for f in dict.fromkeys(files) if f]
