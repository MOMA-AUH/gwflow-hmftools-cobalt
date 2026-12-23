"""Resolve a caller's COBALT computation budget."""

import re
from collections.abc import Mapping
from fractions import Fraction


_REQUIRED = {"cores", "memory", "walltime"}
_ALLOWED = _REQUIRED | {"queue", "account"}


def job_budget(resources):
    if not isinstance(resources, Mapping):
        raise TypeError("resources must be a mapping")
    options = dict(resources)
    for key in options:
        if key not in _ALLOWED:
            raise ValueError(f"Unknown resources key {key!r}. Valid keys are {', '.join(sorted(_ALLOWED))}")
    missing = _REQUIRED - options.keys()
    if missing:
        raise ValueError(f"Missing resources keys: {', '.join(sorted(missing))}")
    if type(options["cores"]) is not int or options["cores"] < 1:
        raise ValueError("cores must be a positive integer")
    for key in ("walltime", "queue", "account"):
        if key in options and (not isinstance(options[key], str) or not options[key].strip()):
            raise ValueError(f"{key} must be a nonempty string")

    # Normalize to whole MiB for both local and Slurm scheduling.
    match = re.fullmatch(r"([0-9]+(?:\.[0-9]+)?)\s*([kmgt])(?:i?b)?",
                         str(options["memory"]).strip(), re.I)
    if not match:
        raise ValueError("memory requires units, for example '8g' or '512MiB'")
    amount, unit = match.groups()
    mib = Fraction(amount) * 1024 ** "kmgt".index(unit.lower()) / 1024
    if mib.denominator != 1 or mib < 2:
        raise ValueError("memory must be a whole number of MiB with at least 1 MiB for the heap")
    options["memory"] = f"{int(mib)}m"
    return options, int(mib) * 3 // 4
