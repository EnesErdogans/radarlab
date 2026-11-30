"""Copy ``<repo>/shared`` into the package data folder ``radarlab/_shared`` (byte-identical).

Usage: ``python3 python/scripts/sync_shared.py`` (run after every edit of shared/).
"""
from __future__ import annotations

import shutil
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "shared"
DST = ROOT / "python" / "src" / "radarlab" / "_shared"


def shared_files(root: Path) -> list[Path]:
    return sorted(p.relative_to(root) for p in root.rglob("*.json"))


def main() -> None:
    if DST.exists():
        shutil.rmtree(DST)
    for rel in shared_files(SRC):
        (DST / rel).parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(SRC / rel, DST / rel)
        print(f"synced {rel}")


if __name__ == "__main__":
    main()
