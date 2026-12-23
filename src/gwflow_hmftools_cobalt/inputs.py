from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class CobaltReference:
    """Uncompressed GRCh38 GC and mappability profile."""

    gc_profile: str | Path
    genome_version: int

    def __post_init__(self):
        if type(self.genome_version) is not int or self.genome_version != 38:
            raise ValueError("COBALT requires genome_version=38")
