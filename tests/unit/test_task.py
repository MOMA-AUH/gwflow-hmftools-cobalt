import json
import shlex
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import gwflow_genomics
from gwflow import Task, Workflow, task_template

from gwflow_hmftools_cobalt import BamSample, CobaltReference, cobalt

BUDGET = {"cores": 2, "memory": "8g", "walltime": "01:00:00"}
REF = CobaltReference("profile.cnp", 38)


def build(tumor="A.01-x_2", normal="Control", resources=BUDGET, image="/test.sif"):
    return cobalt(tumor=BamSample(tumor, "tumor/reads file", "indexes/T"),
                  normal=BamSample(normal, "normal/reads file", "indexes/N"),
                  reference=REF, resources=resources, image=image)


@task_template
def mapping():
    task = Task(inputs=[])
    target = task.target("map", inputs=[], outputs=["reads", "index"])
    target << "touch reads index"
    task.retain("bam", source=target.output("reads"), path="reads")
    task.retain("bai", source=target.output("index"), path="index")
    return task


class CobaltTests(unittest.TestCase):
    def test_explicit_inputs_and_retained_paths(self):
        self.assertIs(BamSample, gwflow_genomics.BamSample)
        task = build()
        self.assertEqual(list(task.targets), ["process"])
        target = task.targets["process"]
        self.assertEqual(target.stage_as, {
            "tumor.bam": "tumor/reads file", "tumor.bam.bai": "indexes/T",
            "normal.bam": "normal/reads file", "normal.bam.bai": "indexes/N",
            "gc_profile.cnp": "profile.cnp",
        })
        self.assertCountEqual(target.inputs, target.stage_as.values())
        self.assertCountEqual(task.inputs, target.inputs)
        expected = {
            "read_depth_ratios": "A.01-x_2.cobalt.ratio.tsv.gz",
            "tumor_segments": "A.01-x_2.cobalt.ratio.pcf",
            "normal_segments": "Control.cobalt.ratio.pcf",
            "tumor_gc_medians": "A.01-x_2.cobalt.gc.median.tsv",
            "normal_gc_medians": "Control.cobalt.gc.median.tsv",
            "normal_ratio_medians": "Control.cobalt.ratio.median.tsv",
            "version": "cobalt.version",
        }
        self.assertCountEqual(target.outputs, expected.values())
        self.assertEqual({k: path for k, (_, path) in task.retained.items()}, expected)

    def test_upstream_outputs(self):
        with tempfile.TemporaryDirectory() as work:
            workflow = Workflow(working_dir=work)
            samples = {}
            for role in ("tumor", "normal"):
                parent = workflow.task(mapping(), key=role)
                samples[role] = BamSample(role, parent.outputs["bam"], parent.outputs["bai"])
            task = cobalt(**samples, reference=REF, resources=BUDGET, image="/test.sif")
            staged = task.targets["process"].stage_as
            for role, sample in samples.items():
                self.assertIs(staged[f"{role}.bam"], sample.bam)
                self.assertIs(staged[f"{role}.bam.bai"], sample.bai)
            self.assertIn("read_depth_ratios", workflow.task(task).outputs)

    def test_reference_and_samples(self):
        for version in (37, "38", 38.0, None):
            with self.subTest(version=version), self.assertRaisesRegex(ValueError, "genome_version"):
                CobaltReference("profile", version)
        with self.assertRaises(TypeError):
            CobaltReference("profile")
        with self.assertRaisesRegex(ValueError, "distinct"):
            build("Case", "Case")
        task = build("Case", "case")
        self.assertEqual(task.retained["tumor_segments"][1], "Case.cobalt.ratio.pcf")
        self.assertEqual(task.retained["normal_segments"][1], "case.cobalt.ratio.pcf")

    def test_full_filename_limits(self):
        for role, suffix in (("tumor", ".cobalt.gc.median.tsv"), ("normal", ".cobalt.ratio.median.tsv")):
            name = "A" * (255 - len(suffix))
            build(**{role: name})
            with self.assertRaisesRegex(ValueError, f"{role}.*255"):
                build(**{role: name + "A"})

    def test_paired_command_and_budget(self):
        budget = dict(BUDGET, queue="long", account="project")
        target = build(resources=budget).targets["process"]
        self.assertEqual(target.options, dict(budget, memory="8192m"))
        self.assertEqual(budget["memory"], "8g")
        args = shlex.split(target.spec)
        self.assertLess(args.index("python"), args.index("&&"))
        self.assertEqual(args[args.index("&&") - 2:args.index("&&")], ["A.01-x_2", "Control"])
        self.assertEqual(args[args.index("cobalt"):], [
            "cobalt", "-Xmx6144m", "-tumor", "A.01-x_2", "-tumor_bam", "tumor.bam",
            "-reference", "Control", "-reference_bam", "normal.bam",
            "-gc_profile", "gc_profile.cnp", "-ref_genome_version", "38",
            "-threads", "2", "-output_dir", "./",
        ])
        self.assertEqual(target.spec, build(resources=dict(BUDGET, walltime="02:00:00")).targets["process"].spec)
        self.assertNotEqual(target.spec, build(resources=dict(BUDGET, cores=1)).targets["process"].spec)
        fractional = build(resources=dict(BUDGET, memory="1025MiB")).targets["process"]
        self.assertIn("-Xmx768m", fractional.spec)

    def test_reject_invalid_budgets(self):
        with self.assertRaises(TypeError):
            build(resources=None)
        for key in BUDGET:
            with self.assertRaisesRegex(ValueError, key):
                build(resources={k: v for k, v in BUDGET.items() if k != key})
        for key, value in [("cores", True), ("cores", 0), ("cores", 2.5), ("memory", "8"),
                           ("memory", "1m"), ("memory", "0.5m"), ("walltime", ""), ("account", None),
                           ("qeue", "test"), ("threads", 2), ("heap", "1g")]:
            with self.subTest(key=key, value=value), self.assertRaisesRegex(ValueError, key):
                build(resources={**BUDGET, key: value})

    def test_image_selection(self):
        ref = "oras://ghcr.io/moma-auh/gwflow-hmftools-cobalt@sha256:" + "a" * 64
        with tempfile.TemporaryDirectory() as work, patch("gwflow_hmftools_cobalt.task.files", return_value=Path(work)):
            manifest = Path(work, "image-manifest.json")
            Path(work, "preflight.py").write_text("pass")
            manifest.write_text("{}")
            with self.assertRaisesRegex(ValueError, "absolute"):
                build(image=None)
            manifest.write_text(json.dumps({"runtime": {"registry_ref": ref}}))
            self.assertEqual(str(build(image=None).targets["process"].image), ref)
            self.assertEqual(str(build().targets["process"].image), "/test.sif")
            with self.assertRaisesRegex(ValueError, "absolute"):
                build(image="relative.sif")
