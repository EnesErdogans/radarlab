"""G1b materials and Fresnel (docs/design/3d.md §3, §7 row S8 R2; golden materials.json)."""
import json
from pathlib import Path

import numpy as np
import pytest

from radarlab import golden_em
from radarlab.em.fresnel import csqrt, layered_gamma
from radarlab.em.materials import MaterialWarning, get_material, material_ids

GOLDEN = Path(__file__).resolve().parents[2] / "golden"
db = lambda g: 10 * np.log10(abs(complex(g)) ** 2)  # noqa: E731


def test_fresnel_reference():
    assert db(get_material("abs").gamma(77e9, 0.0)[0]) == pytest.approx(-12.5992, abs=1e-3)
    assert abs(complex(get_material("skin").gamma(60e9, 0.0)[0])) ** 2 == pytest.approx(0.37759, abs=1e-5)
    th = np.deg2rad(np.arange(6000, 8501) / 100)
    tm = np.abs(get_material("skin").gamma(77e9, th)[1])
    assert np.rad2deg(th[np.argmin(tm)]) == pytest.approx(73.0, abs=0.06)
    assert tm.min() == pytest.approx(0.2209, abs=1e-4)
    te, tm80 = get_material("asphalt").gamma(77e9, np.deg2rad(80.0))
    assert abs(te) == pytest.approx(0.792, abs=1e-3) and abs(tm80) == pytest.approx(0.458, abs=1e-3)
    slab = layered_gamma([get_material("abs").eps(60e9)], [1.5e-3], 1 + 0j, 60e9, 0.0)[0]
    assert db(slab) == pytest.approx(-26.157, abs=1e-3)
    assert db(get_material("abs_2mm").gamma(77e9, 0.0)[0]) == pytest.approx(-8.066, abs=1e-3)
    cf = get_material("cfrp")
    for f, par, perp in ((24e9, -0.142, -2.016), (60e9, -0.224, -3.208), (77e9, -0.254, -3.645)):
        assert db(cf.gamma(f, 0.0)[0]) == pytest.approx(par, abs=1e-3)
        assert db(cf.gamma(f, 0.0, perp=True)[0]) == pytest.approx(perp, abs=1e-3)


def test_pec_and_normalisation():
    for mid in ("pec", "aluminium"):
        gt = get_material(mid).gamma_tilde(77e9, 0.0)
        assert abs(complex(gt[0]) - complex(gt[1])) < 1e-12       # equal at normal incidence
    te, tm = get_material("pec").gamma(77e9, 0.3)
    assert complex(te) == -1 and complex(tm) == 1
    # slab in air reduces to the Airy form
    e, d, f, t = get_material("abs").eps(77e9), 2e-3, 77e9, 0.4
    from radarlab.em.fresnel import interface, kz
    P = np.exp(-2j * 2 * np.pi * f / 299792458.0 * d * kz(e, t))
    for r, g in zip(interface(1 + 0j, e, t), layered_gamma([e], [d], 1 + 0j, f, t)):
        assert abs(r * (1 - P) / (1 - r * r * P) - g) < 1e-14


def test_csqrt_branch():
    assert csqrt(complex(-1, -0.0)) == 1j                # sgn(0) = +1 (3d.md §1.10)
    assert csqrt(complex(-1, -1e-300)).imag < 0
    for z in (3 + 4j, -3 - 4j, 2.6 - 0.0156j, 1e-20 - 1j):
        assert abs(csqrt(z) - np.sqrt(z)) <= 1e-15 * abs(np.sqrt(z))


def test_itu_out_of_range_warns():
    with pytest.warns(MaterialWarning):
        get_material("glass").eps(200e9)


def test_every_material_has_source():
    for mid in material_ids():
        m = get_material(mid)
        assert m.source and m.quality in ("measured", "cited-range", "estimate")
        m.gamma(77e9, 0.5)


def _cmp(a, b, path=""):
    if isinstance(a, dict):
        assert a.keys() == b.keys(), path
        for k in a:
            _cmp(a[k], b[k], f"{path}.{k}")
    elif isinstance(a, list):
        assert len(a) == len(b), path
        for i, (x, y) in enumerate(zip(a, b)):
            _cmp(x, y, f"{path}[{i}]")
    elif isinstance(a, float) and not isinstance(a, bool):
        assert abs(a - b) <= max(1e-12 * abs(b), 1e-15), (path, a, b)
    else:
        assert a == b, path


@pytest.mark.parametrize("name", list(golden_em.ALL_EM_CASES))
def test_em_golden_up_to_date(name):
    p = GOLDEN / f"{name}.json"
    if not p.exists():
        pytest.skip("golden not exported")
    _cmp(json.loads(p.read_text()), json.loads(json.dumps(golden_em.ALL_EM_CASES[name]())))
