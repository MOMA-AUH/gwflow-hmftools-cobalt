"""One COBALT Task per matched tumor and normal pair."""

from gwflow_genomics import BamSample

from .inputs import CobaltReference
from .task import cobalt

__all__ = ["BamSample", "CobaltReference", "cobalt"]
