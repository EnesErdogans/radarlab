"""shared/ loader and packaged copy (docs/design/3d.md §6.3)."""
from pathlib import Path

import radarlab
from radarlab.shared import load_materials, shared_dir

ROOT = Path(radarlab.__file__).resolve().parents[3]


def test_shared_dir_is_repo():
    assert shared_dir() == ROOT / "shared"


def test_packaged_copy_identical():
    src, dst = ROOT / "shared", Path(radarlab.__file__).resolve().parent / "_shared"
    files = sorted(p.relative_to(src) for p in src.rglob("*.json"))
    assert files == sorted(p.relative_to(dst) for p in dst.rglob("*.json"))
    for rel in files:
        assert (src / rel).read_bytes() == (dst / rel).read_bytes(), rel


def test_materials_file_valid():
    m = load_materials()
    assert m["conventionVersion"] == 3 and m["schemaVersion"] == 1
    ids = [e["id"] for e in m["materials"]]
    assert len(ids) == len(set(ids))
    for e in m["materials"]:
        assert set(e) == {"id", "name", "model", "source", "quality"}
        assert e["source"] and e["quality"] in ("measured", "cited-range", "estimate")
    try:
        import jsonschema
    except ImportError:
        return
    import json
    schema = json.loads((ROOT / "shared/schema/material.schema.json").read_text())
    jsonschema.validate(m, schema)
