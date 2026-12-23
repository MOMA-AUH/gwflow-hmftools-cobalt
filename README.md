# gwflow-hmftools-cobalt

Run [HMFtools COBALT 3.0](https://github.com/hartwigmedical/hmftools/tree/cobalt-v3.0/cobalt)
on matched tumor and normal whole-genome BAMs. The Task computes read-depth
ratios and segments and retains seven files.

## Use in a Workflow

Use Python 3.12, gwflow 1.1.0 or later in the 1.x series, and exactly
`gwflow-genomics=0.1.0=py_0`. This package re-exports its `BamSample` class.

Development builds require an absolute local Apptainer SIF path in `image=`.
Release builds use a digest-pinned image by default. Set `GWFLOW_IMAGE_CACHE`
to an absolute directory shared by the submission host and workers if needed.

```python
from gwflow import Workflow
from gwflow_hmftools_cobalt import BamSample, CobaltReference, cobalt

gwf = Workflow(defaults={"cores": 1, "memory": "1g", "walltime": "00:10:00"})
analysis = gwf.task(
    cobalt(
        tumor=BamSample("Case-T", "data/tumor/reads.bam", "indexes/tumor.bai"),
        normal=BamSample("Case-N", "data/normal/reads.bam", "indexes/normal.bai"),
        reference=CobaltReference(gc_profile="data/profile.cnp", genome_version=38),
        resources={"cores": 2, "memory": "8g", "walltime": "01:00:00"},
        image="/shared/dev/cobalt.sif",
    ),
    key="example",
)
```

Choose a budget for your data and site. Supply all three resource fields.
The only optional fields are `queue` and `account` for Slurm. COBALT uses
the requested core count for `-threads`. Specify memory in whole MiB with
binary units such as `8g` or `8192MiB`. The Java heap gets 75% rounded down
to whole MiB, giving `-Xmx6144m` for 8 GiB. Preparation and completion use
separate gwflow settings.

## Inputs

Supply two coordinate-sorted BAMs, their BAI indexes, and the matching
uncompressed GRCh38 GC and mappability profile. The BAM and BAI can be paths
or named outputs such as `tumor_redux.outputs["bam"]` and
`tumor_redux.outputs["bai"]`. gwflow stages the five files as `tumor.bam`,
`tumor.bam.bai`, `normal.bam`, `normal.bam.bai`, and `gc_profile.cnp`.
The original files can have independent names and locations.

Use distinct, case-sensitive sample names matching
`[A-Za-z0-9][A-Za-z0-9._-]*` and a case-sensitive filesystem. The Task
checks complete output filenames against a 255-byte limit during Workflow
construction. Before Java starts, Samtools reads both BAM headers. Each
must contain at least one read group, and every read group's `SM` must match
the supplied sample name exactly. Callers are responsible for assigning
the two samples to the correct roles.

## Retained outputs

| Task handle | File for the example |
| --- | --- |
| `analysis.outputs["read_depth_ratios"]` | `Case-T.cobalt.ratio.tsv.gz` |
| `analysis.outputs["tumor_segments"]` | `Case-T.cobalt.ratio.pcf` |
| `analysis.outputs["normal_segments"]` | `Case-N.cobalt.ratio.pcf` |
| `analysis.outputs["tumor_gc_medians"]` | `Case-T.cobalt.gc.median.tsv` |
| `analysis.outputs["normal_gc_medians"]` | `Case-N.cobalt.gc.median.tsv` |
| `analysis.outputs["normal_ratio_medians"]` | `Case-N.cobalt.ratio.median.tsv` |
| `analysis.outputs["version"]` | `cobalt.version` |

Completion requires a successful command and all seven regular files.
Only the synthetic integration test checks the output contents.

## Test a checkout

Use x86-64 Linux, Python 3.12, native Apptainer, and Conda with conda-build.
The [Linux lock](images/runtime/envs/runtime/conda-linux-64.lock) pins
`bioconda::hmftools-cobalt=3.0=hdfd78af_1`, OpenJDK 17.0.18, Samtools 1.25,
Python, and their Conda dependencies by SHA-256. The [image test](images/runtime/Apptainer.def)
checks the packaged COBALT launcher and loads the R dependencies
`dplyr` and `copynumber`.

Until the shared package is published, build it from the pinned source in
a temporary local channel. From the repository root, run the following
commands in a fresh shell with the build tools active.

```bash
scratch=$(mktemp -d)
git clone https://github.com/MOMA-AUH/gwflow-genomics.git "$scratch/genomics"
git -C "$scratch/genomics" checkout --detach be9ec31043b41d011f349e49ae1fc261c0c373dc
export GWFLOW_LOCAL_CHANNEL="$scratch/shared"
bash "$scratch/genomics/scripts/build-package.sh" "$GWFLOW_LOCAL_CHANNEL/noarch"
conda index "$GWFLOW_LOCAL_CHANNEL"
python scripts/runtime_image.py ci "$scratch/image"
bash scripts/build-package.sh "$scratch/package"
bash scripts/validate-package.sh "$scratch"/package/*.conda \
  "$scratch/image/runtime.sif" "$scratch/test" 1.1.0
```

The test generates [synthetic paired inputs](example/prepare.py),
runs the [example Workflow](example/workflow.py), and checks for a window
with finite, positive ratios for both samples. It verifies reuse after
cleanup and a new computation after changing the core count. The example
uses `WORKFLOW_SIF` to supply the absolute image path for local builds.

With gwflow and the pinned shared package installed, run the unit tests with
`PYTHONPATH=src python -m unittest discover -s tests/unit -v`.
See [the release guide](docs/releasing.md) for publication checks.
