"""Access to the hand-authored ``shared/`` inputs (docs/design/3d.md §6.3).

The repository copy ``<repo>/shared`` wins; an installed package falls back to the
packaged copy ``radarlab/_shared`` (kept byte-identical by ``scripts/sync_shared.py``).
"""
from __future__ import annotations

import copy
import json
from functools import lru_cache
from pathlib import Path

import radarlab

_PKG = Path(radarlab.__file__).resolve().parent


def shared_dir() -> Path:
    """Directory holding the shared JSON files."""
    repo = Path(radarlab.__file__).resolve().parents[3] / "shared"
    if (repo / "materials.json").is_file():
        return repo
    return _PKG / "_shared"


@lru_cache(maxsize=None)
def _load(name: str, root: str) -> object:
    with open(Path(root) / name, encoding="utf-8") as f:
        return json.load(f)


def load_shared(name: str) -> object:
    """Parsed JSON of ``shared/<name>`` (a deep copy; callers may mutate it)."""
    return copy.deepcopy(_load(name, str(shared_dir())))


def load_materials() -> dict:
    """``shared/materials.json`` as a dict."""
    return load_shared("materials.json")  # type: ignore[return-value]
