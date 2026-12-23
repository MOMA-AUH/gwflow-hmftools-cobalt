import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_hmftools_cobalt import BamSample, CobaltReference, cobalt

profile = tomllib.loads(Path(__file__).with_name("profile.toml").read_text())
gwf = Workflow(defaults={"cores": 1, "memory": "1g", "walltime": "00:10:00"})
analysis = gwf.task(
    cobalt(
        tumor=BamSample("Case-T", "data/tumor/reads.bam", "indexes/tumor.bai"),
        normal=BamSample("Case-N", "data/normal/reads.bam", "indexes/normal.bai"),
        reference=CobaltReference(gc_profile="data/profile.cnp", genome_version=38),
        resources=profile["resources"],
        image=os.environ.get("WORKFLOW_SIF"),
    ),
    key="example",
    result_dir="cobalt",
)
