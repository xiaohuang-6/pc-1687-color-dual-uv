#!/usr/bin/env python3
"""Generate deterministic manifest.json with SHA-256 digests for all repo files."""
from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from guard import enforce_no_optimize, sha256_file, write_json

enforce_no_optimize()


def main() -> None:
    root = Path(__file__).resolve().parent.parent
    entries = []
    for p in sorted(root.rglob("*")):
        if not p.is_file():
            continue
        rel = p.relative_to(root).as_posix()
        if rel == "manifest.json" or rel.startswith(".git/") or rel.endswith(".pyc") or "__pycache__" in rel:
            continue
        # Skip compiled binary artifact if present (rebuilt by reproduce.sh)
        if rel == "cpp/verify_pc1687":
            continue
        entries.append({
            "path": rel,
            "bytes": p.stat().st_size,
            "sha256": sha256_file(p),
        })
    manifest = {
        "problem": "PC-1687",
        "file_count": len(entries),
        "files": entries,
    }
    write_json(root / "manifest.json", manifest)
    print(f"Wrote manifest.json ({len(entries)} files)")


if __name__ == "__main__":
    main()
