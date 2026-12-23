"""Standalone header checks embedded in the tracked computation command."""

import subprocess
import sys


def check_header(bam, header, sample_name):
    groups = 0
    for line in header.splitlines():
        kind, *fields = line.split("\t")
        if kind != "@RG":
            continue
        groups += 1
        names = [field[3:] for field in fields if field.startswith("SM:")]
        if names != [sample_name]:
            raise ValueError(f"{bam}: @RG {groups} must have SM {sample_name!r}, found {names!r}")
    if not groups:
        raise ValueError(f"{bam}: missing @RG records")


if __name__ == "__main__":
    for bam, name in zip(("tumor.bam", "normal.bam"), sys.argv[1:], strict=True):
        header = subprocess.check_output(["samtools", "view", "-H", "--no-PG", bam], text=True)
        try:
            check_header(bam, header, name)
        except ValueError as error:
            sys.exit(f"COBALT input check failed: {error}")
