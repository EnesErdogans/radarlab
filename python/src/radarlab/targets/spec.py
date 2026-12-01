r"""TargetSpec parsing (docs/design/3d.md §2.1): defaults from ``shared/targets.json[class]`` are
deep-merged under the spec (spec wins, lists replaced). Unknown keys are an error."""
from __future__ import annotations

import copy
from typing import Any

from ..geom import attitude_from_spec, trajectory_from_spec
from ..shared import load_shared

TOP_KEYS = {"id", "class", "seed", "trajectory", "attitude", "params", "rcsScaleDb", "swerling", "primitives",
            "occluders"}


def class_defaults(cls: str) -> dict:
    d = load_shared("targets.json")["classes"]  # type: ignore[index]
    if cls not in d:
        raise ValueError(f"unknown target class {cls!r}")
    return d[cls]


def deep_merge(base: Any, over: Any) -> Any:
    if isinstance(base, dict) and isinstance(over, dict):
        out = copy.deepcopy(base)
        for k, v in over.items():
            out[k] = deep_merge(base[k], v) if k in base else copy.deepcopy(v)
        return out
    return copy.deepcopy(over)


def resolve_spec(spec: dict) -> dict:
    """Validated spec with class defaults merged in."""
    bad = set(spec) - TOP_KEYS
    if bad:
        raise ValueError(f"unknown TargetSpec keys {sorted(bad)}")
    cls = spec.get("class")
    dfl = class_defaults(cls)
    if "trajectory" not in spec:
        raise ValueError("TargetSpec needs a trajectory")
    pbad = set(spec.get("params", {})) - set(dfl.get("params", {}))
    if pbad:
        raise ValueError(f"unknown params for class {cls}: {sorted(pbad)}")
    if cls != "custom" and ("primitives" in spec or "occluders" in spec):
        raise ValueError("primitives/occluders are only allowed for class 'custom'")
    out = {"id": int(spec.get("id", 0)), "class": cls, "seed": int(spec.get("seed", 0)),
           "trajectory": copy.deepcopy(spec["trajectory"]),
           "attitude": deep_merge(dfl.get("attitude", {}), spec.get("attitude", {})),
           "params": deep_merge(dfl.get("params", {}), spec.get("params", {})),
           "rcsScaleDb": float(spec.get("rcsScaleDb", dfl.get("rcsScaleDb", 0.0))),
           "swerling": int(spec.get("swerling", dfl.get("swerling", 0)))}
    if cls == "custom":
        out["primitives"] = copy.deepcopy(spec.get("primitives", []))
        out["occluders"] = copy.deepcopy(spec.get("occluders", []))
    return out


def from_spec(spec: dict):
    """Build a :class:`radarlab.targets.assemble.Target3D` from a TargetSpec dict."""
    from . import CLASSES
    r = resolve_spec(spec)
    traj = trajectory_from_spec(r["trajectory"])
    att = attitude_from_spec(r["attitude"])
    return CLASSES[r["class"]](r, traj, att, r["params"], r["seed"], r["rcsScaleDb"], r["swerling"], r["id"])
