"""Self-occlusion (3d.md §2.7, §7 row S2-F13/S8-F6)."""
import numpy as np

from radarlab.geom import MountPose
from radarlab.targets import from_spec
from radarlab.targets.occlusion import segment_hits_box


def test_slab_test():
    I = np.eye(3)
    assert segment_hits_box([0, -2, 0], [0, 2, 0], [0, 0, 0], I, [0.5, 0.5, 0.5])
    assert not segment_hits_box([0, -2, 0], [0, -1, 0], [0, 0, 0], I, [0.5, 0.5, 0.5])
    assert not segment_hits_box([1, -2, 0], [1, 2, 0], [0, 0, 0], I, [0.5, 0.5, 0.5])
    # starting inside the box (own host) is a hit unless skipped by the caller
    assert segment_hits_box([0, 0, 0], [0, 5, 0], [0, 0, 0], I, [0.5, 0.5, 0.5])


def test_car_far_side():
    """Car heading 90°, radar on the car's right (+x body) side: far wheels and the far side panel
    have V·O = 0; the near wheel sidewalls are visible."""
    car = from_spec({"class": "car", "trajectory": {"type": "cv", "p0": [0, 0, 0], "v0": [5, 0, 0]}})
    m = MountPose([0.0, -20.0, 0.6])          # body +x of a car heading +x is world −y
    s = car.samples(np.array([0.0]), m, 77e9)
    vo = {n: abs(a[0]) > 0 for n, a in zip(s.names, s.amp)}
    for tag in ("LF", "LB"):
        assert not vo["tread" + tag] and not vo["sidewall" + tag] and not vo["hub" + tag]
    assert not vo["sideLeft"] and not vo["sideWindowLeft"]
    for tag in ("RF", "RB"):
        assert vo["sidewall" + tag] and vo["hub" + tag]
    assert vo["sideRight"]
    i = s.names.index("treadLF")
    assert s.occluded[i]                      # box test, not only back-face


def test_pedestrian_torso_shadows_far_arm():
    ped = from_spec({"class": "pedestrian", "seed": 1, "trajectory": {"type": "cv", "p0": [0, 0, 0], "v0": [1.4, 0, 0]},
                     "params": {"phase0": 0.0}})
    m = MountPose([0.0, -15.0, 1.3])          # walker moving +x, radar on its right side
    s = ped.samples(np.array([0.0]), m, 77e9)
    occ = dict(zip(s.names, s.occluded))
    assert occ["upperArmL"] and not occ["upperArmR"] and not occ["torso"]
