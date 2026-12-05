"""Presets from shared/presets.json (3d.md §6.3, §7 row S7-F3)."""
import numpy as np
import pytest

import radarlab as rl
from radarlab.config import preset_entry, preset_names, processing_defaults
from radarlab.golden import case_presets
from radarlab.shared import load_shared

from _golden3d import compare, fresh, load


@pytest.mark.parametrize("name", preset_names())
def test_presets_equal_shared(name):
    e = preset_entry(name)
    d = rl.RadarConfig.from_preset(name).to_dict()
    m = d.pop("mount", None)
    assert d == e["config"]
    mount = e["mount"]
    exp = {"position": [float(x) for x in mount["position"]], "yaw": float(np.deg2rad(mount.get("yawDeg", 0))),
           "pitch": float(np.deg2rad(mount.get("pitchDeg", 0))), "roll": float(np.deg2rad(mount.get("rollDeg", 0)))}
    if m is None:
        assert exp == {"position": [0.0, 0.0, 0.0], "yaw": 0.0, "pitch": 0.0, "roll": 0.0}
    else:
        assert m == pytest.approx(exp)


def test_legacy_functions_have_no_mount():
    for name, fn in rl.PRESETS.items():
        cfg = fn()
        assert cfg.mount is None
        assert cfg.to_dict() == preset_entry(name)["config"]


def test_mount_heights_and_processing_defaults():
    h = {n: rl.RadarConfig.from_preset(n).mount_pose.position[2] for n in preset_names()}
    assert h["automotive_77ghz"] == 0.5 and h["awr1843_like"] == 1.0 and h["drone_24ghz"] == 1.5
    assert h["micro_doppler_24ghz"] == 1.0
    assert rl.RadarConfig.from_preset("drone_24ghz").mount_pose.pitch == pytest.approx(np.deg2rad(10))
    p = processing_defaults("automotive_77ghz")
    assert p["mti"] is False and p["angleWindow"] == "rect" and p["snrRefDb"] == 20.0
    assert {"web_automotive_short", "web_drone_1tx", "web_micro_doppler_duty"} <= set(preset_names())
    assert load_shared("presets.json")["conventionVersion"] == 3


def test_golden_presets():
    compare(load("presets"), fresh(case_presets()), rel=1e-12, abs_=1e-12)
