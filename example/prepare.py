"""Generate small synthetic BAMs and a matching GC profile for the example."""

import subprocess
from pathlib import Path

WINDOWS = 1200


def gc_percent(window):
    return 40 + window % 11


def make_bam(role, sample, offset):
    directory = Path("data", role)
    directory.mkdir(parents=True, exist_ok=True)
    bam = directory / "reads.bam"
    sam = directory / "reads.sam"
    with sam.open("w") as out:
        print("@HD\tVN:1.6\tSO:coordinate", file=out)
        print(f"@SQ\tSN:chr21\tLN:{WINDOWS * 1000}", file=out)
        print(f"@RG\tID:one\tSM:{sample}", file=out)
        for window in range(WINDOWS):
            gc = gc_percent(window)
            sequence = "C" * gc + "A" * (100 - gc)
            for read in range(25 + (window + offset) % 5):
                position = window * 1000 + 1 + read * 30
                print(f"r{window}_{read}\t0\tchr21\t{position}\t60\t100M\t*\t0\t0\t"
                      f"{sequence}\t{'I' * 100}\tRG:Z:one", file=out)
    subprocess.run(["samtools", "view", "-b", "-o", bam, sam], check=True)
    sam.unlink()
    subprocess.run(["samtools", "index", bam, f"indexes/{role}.bai"], check=True)


if __name__ == "__main__":
    Path("indexes").mkdir(exist_ok=True)
    make_bam("tumor", "Case-T", 0)
    make_bam("normal", "Case-N", 2)
    with Path("data/profile.cnp").open("w") as profile:
        for i in range(WINDOWS):
            print(f"chr21\t{i * 1000}\t{gc_percent(i) / 100}\t1\t1", file=profile)
