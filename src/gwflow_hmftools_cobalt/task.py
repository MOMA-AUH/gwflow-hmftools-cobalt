import json
import shlex
from collections.abc import Mapping
from importlib.resources import files
from pathlib import Path

from gwflow import Task, task_template
from gwflow_genomics import BamSample

from .inputs import CobaltReference
from .resources import job_budget

_PREFIX = "/opt/conda/envs/runtime"


def _image(path):
    if path is not None:
        path = Path(path)
        if not path.is_absolute() or not path.name:
            raise ValueError("image must be an absolute path to a staged SIF")
        return path
    manifest = json.loads(files(__package__).joinpath("image-manifest.json").read_text())
    if not manifest:
        raise ValueError("This build has no published image. Pass image= with an absolute SIF path.")
    return manifest["runtime"]["registry_ref"]


def _command(tumor, normal, cores, heap_mib):
    run = ["micromamba", "run", "-p", _PREFIX]
    # Include the checks in the command so changing them invalidates reuse.
    checks = files(__package__).joinpath("preflight.py").read_text()
    preflight = shlex.join([*run, "python", "-Ic", checks, tumor, normal])
    process = shlex.join([
        *run, "cobalt", f"-Xmx{heap_mib}m",
        "-tumor", tumor, "-tumor_bam", "tumor.bam",
        "-reference", normal, "-reference_bam", "normal.bam",
        "-gc_profile", "gc_profile.cnp", "-ref_genome_version", "38",
        "-threads", str(cores), "-output_dir", "./",
    ])
    return f"{preflight} && {process}"


@task_template
def cobalt(*, tumor: BamSample, normal: BamSample, reference: CobaltReference,
           resources: Mapping, image: str | Path | None = None) -> Task:
    """Calculate read-depth ratios and segments for paired tumor and normal WGS."""
    if not isinstance(tumor, BamSample) or not isinstance(normal, BamSample):
        raise TypeError("tumor and normal must each be a BamSample")
    if not isinstance(reference, CobaltReference):
        raise TypeError("reference must be a CobaltReference")
    if tumor.sample_name == normal.sample_name:
        raise ValueError("tumor and normal must have distinct sample names")
    options, heap_mib = job_budget(resources)
    outputs = {
        "read_depth_ratios": f"{tumor.sample_name}.cobalt.ratio.tsv.gz",
        "tumor_segments": f"{tumor.sample_name}.cobalt.ratio.pcf",
        "normal_segments": f"{normal.sample_name}.cobalt.ratio.pcf",
        "tumor_gc_medians": f"{tumor.sample_name}.cobalt.gc.median.tsv",
        "normal_gc_medians": f"{normal.sample_name}.cobalt.gc.median.tsv",
        "normal_ratio_medians": f"{normal.sample_name}.cobalt.ratio.median.tsv",
        "version": "cobalt.version",
    }
    for key, filename in outputs.items():
        if len(filename.encode()) > 255:
            raise ValueError(f"{key} filename exceeds 255 bytes: {filename!r}")
    staged = {
        "tumor.bam": tumor.bam,
        "tumor.bam.bai": tumor.bai,
        "normal.bam": normal.bam,
        "normal.bam.bai": normal.bai,
        "gc_profile.cnp": reference.gc_profile,
    }
    task = Task(inputs=list(staged.values()))
    target = task.target("process", inputs=task.inputs, stage_as=staged,
                         outputs=list(outputs.values()), image=_image(image), **options)
    target << _command(tumor.sample_name, normal.sample_name, options["cores"], heap_mib)
    for key, filename in outputs.items():
        task.retain(key, source=target.output(filename), path=filename)
    return task
