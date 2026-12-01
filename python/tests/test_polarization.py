"""G1b polarization (docs/design/3d.md §2.5, §7 row S8-F8)."""
import numpy as np
import pytest

import radarlab as rl
from radarlab.em.primitives import evaluate_primitive as ev

Z = np.array([0.0, 0.0, 1.0])
H = np.array([1.0, 0.0, 0.0])


def _rz(deg):
    c, s = np.cos(np.deg2rad(deg)), np.sin(np.deg2rad(deg))
    return [[c, s, 0.0], [-s, c, 0.0], [0.0, 0.0, 1.0]]


def p(x):
    return 10 * np.log10(x)


def test_dihedral_roll():
    out = []
    for roll in (0.0, 22.5, 45.0):
        r = ev({"kind": "dihedral", "a": 0.1, "b": 0.1, "material": "pec", "axes": _rz(roll)}, Z, 77e9, H, H)
        out.append(r.sigma * abs(r.m) ** 2)
    assert p(out[0]) == pytest.approx(22.20, abs=0.01)
    assert p(out[1]) == pytest.approx(19.19, abs=0.01)
    assert out[2] == 0 or p(out[2]) < -100
    # cross-pol at 45° is the full return; PEC m = −cos 2α
    r = ev({"kind": "dihedral", "a": 0.1, "b": 0.1, "axes": _rz(45.0)}, Z, 77e9, H, [0.0, 1.0, 0.0])
    assert abs(r.m) == pytest.approx(1.0, abs=1e-12)
    assert ev({"kind": "dihedral", "a": 0.1, "b": 0.1}, Z, 77e9, H, H).m == pytest.approx(-1.0, abs=1e-12)
    # trihedral: roll-invariant
    t0 = ev({"kind": "trihedral", "a": 0.1, "material": "aluminium"}, Z, 77e9, H, H)
    for roll in (10.0, 45.0, 77.0):
        t = ev({"kind": "trihedral", "a": 0.1, "material": "aluminium", "axes": _rz(roll)}, Z, 77e9, H, H)
        assert abs(t.sigma * abs(t.m) ** 2 - t0.sigma * abs(t0.m) ** 2) <= 1e-12 * t0.sigma


def test_single_bounce_te_tm_and_brewster():
    # glass plate tilted 60°: TM (V, in the plane of incidence) is weaker than TE (H)
    s = np.array([0.0, np.sin(np.deg2rad(60)), np.cos(np.deg2rad(60))])
    plate = {"kind": "plate", "a": 0.3, "b": 0.3, "material": "glass"}
    hv = np.array([1.0, 0.0, 0.0])
    v = np.cross(s, hv)
    assert abs(ev(plate, s, 77e9, v, v).m) < abs(ev(plate, s, 77e9, hv, hv).m)
    assert abs(ev(plate, s, 77e9, hv, v).m) < 1e-12                 # no cross-pol from a single bounce


def test_cfrp_anisotropy():
    plate = {"kind": "plate", "a": 0.1, "b": 0.02, "material": "cfrp"}
    par = abs(ev(plate, Z, 77e9, H, H).m) ** 2
    perp = abs(ev(plate, Z, 77e9, [0.0, 1.0, 0.0], [0.0, 1.0, 0.0]).m) ** 2
    assert 10 * np.log10(par) == pytest.approx(-0.254, abs=1e-3)
    assert 10 * np.log10(perp) == pytest.approx(-3.645, abs=1e-3)


def test_config_polarization_roundtrip():
    c = rl.automotive_77ghz()
    assert "polarization" not in c.to_dict() and list(c.pol_tx) == [1, 0, 0]
    c2 = c.replace(polarization={"tx": [0, 0, 2], "rx": [0, 0, 1]})
    d = c2.to_dict()
    assert d["polarization"] == {"tx": [0.0, 0.0, 1.0], "rx": [0.0, 0.0, 1.0]}
    assert rl.RadarConfig.from_dict(d).polarization == c2.polarization
    with pytest.raises(ValueError):
        c.replace(polarization={"tx": [0, 0, 0]})
