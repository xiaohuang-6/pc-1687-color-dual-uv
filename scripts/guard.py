"""Runtime hygiene guard and deterministic serialization utilities for PC-1687."""
from __future__ import annotations

import hashlib
import json
import os
import sys
from fractions import Fraction
from pathlib import Path
from typing import Any


def enforce_no_optimize() -> None:
    """Refuse Python optimization modes (-O / PYTHONOPTIMIZE) with exit code 2."""
    opt_env = os.environ.get("PYTHONOPTIMIZE", "")
    if (not __debug__) or (opt_env != "" and opt_env != "0"):
        sys.stderr.write(
            "ERROR: Optimization flags (-O / -OO / PYTHONOPTIMIZE) are forbidden; "
            "all runtime assertions must remain active. Exiting with code 2.\n"
        )
        raise SystemExit(2)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def frac_to_str(x: Fraction) -> str:
    return f"{x.numerator}" if x.denominator == 1 else f"{x.numerator}/{x.denominator}"


def canonical_json_dumps(obj: Any) -> str:
    return json.dumps(obj, indent=2, sort_keys=True, ensure_ascii=True) + "\n"


def write_json(path: Path, obj: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(canonical_json_dumps(obj), encoding="utf-8")


enforce_no_optimize()
