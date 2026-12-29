"""
Tests of scb/thermal_recoil.py on a synthetic table (no TPM run needed).

    python -m pytest scb/test_thermal_recoil.py          # the Scarabaeus venv also runs the SCB part
"""

import json
import os
import sys
from types import SimpleNamespace

import numpy as np
import pytest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from thermal_recoil import ThermalRecoil  # noqa: E402

M1, M2 = 5.0e11, 4.0e9  # kg
T = np.array([0.0, 100.0, 200.0, 300.0]) + 8.2e8  # s TDB


def _table(tmp_path, **over):
    F1 = np.array([[1.0, 0.0, 0.0], [2.0, 0.0, 0.0], [2.0, 2.0, 0.0], [0.0, 0.0, 1.0]])
    F2 = 0.01 * np.array([[0.0, 1.0, 0.0], [0.0, 3.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, -1.0]])

    def body(naif, frame, m, F):
        return {
            "spice_name": None, "naif_id": naif, "body_fixed_frame": frame,
            "mass": {"value": m, "units": "kg", "source": "test"},
            "force": {"frame": "J2000", "units": "N", "values": F.tolist()},
            "torque": {"frame": "J2000", "units": "N*m", "about": "body-fixed origin", "values": (10 * F).tolist()},
            "force_body_fixed": {"frame": frame, "units": "N", "values": F.tolist()},
            "torque_body_fixed": {"frame": frame, "units": "N*m", "about": "body-fixed origin", "values": F.tolist()},
            "volume_centroid": {"frame": frame, "units": "m", "value": [1.0, 2.0, 3.0]},
            "torque_about_centroid": {"frame": "J2000", "units": "N*m", "about": "volume centroid",
                                      "values": (-10 * F).tolist()},
            "absorbed_power": {"units": "W", "values": [1.0] * len(T)},
            "emitted_power": {"units": "W", "values": [1.0] * len(T)},
        }

    doc = {
        "format": "didymos-tpm-scb", "format_version": 1, "metadata": {},
        "epochs": {"system": "TDB", "units": "s", "reference": "J2000", "values": T.tolist()},
        "bodies": {"DIDYMOS": body(-658030, "DIDYMOS_FIXED", M1, F1),
                   "DIMORPHOS": body(-658031, "DIMORPHOS_FIXED", M2, F2)},
    }
    doc.update(over)
    p = tmp_path / "scb_thermal_recoil.json"
    p.write_text(json.dumps(doc))
    return p, F1, F2


def test_samples_and_interpolation(tmp_path):
    p, F1, F2 = _table(tmp_path)
    r = ThermalRecoil(p)
    assert r.frame == "J2000" and r.bodies == ["DIDYMOS", "DIMORPHOS"]
    assert np.allclose(r.force("DIDYMOS", T[1]), F1[1])
    assert np.allclose(r.force(-658031, T[2]), F2[2])  # NAIF id lookup
    assert np.allclose(r.force("didymos", 0.5 * (T[0] + T[1])), 0.5 * (F1[0] + F1[1]))  # linear
    assert np.allclose(r.torque("DIDYMOS", T[3]), 10 * F1[3])
    assert np.allclose(r.torque("DIDYMOS", T[3], about="centroid"), -10 * F1[3])
    assert np.allclose(r.volume_centroid["DIMORPHOS"], [1.0, 2.0, 3.0])
    with pytest.raises(ValueError):
        r.torque("DIDYMOS", T[0], about="somewhere")
    assert np.allclose(r.acceleration("DIMORPHOS", T[1]), 1e-3 * F2[1] / M2)  # km/s^2
    assert np.allclose(r.force("DIDYMOS", T[-1]), F1[-1])  # end point is inside


def test_outside_window(tmp_path):
    p, _, _ = _table(tmp_path)
    with pytest.raises(ThermalRecoil.EpochError):
        ThermalRecoil(p).force("DIDYMOS", T[-1] + 1.0)
    assert np.all(ThermalRecoil(p, outside="zero").force("DIDYMOS", T[0] - 1.0) == 0.0)


def test_origin_terms_and_mass_override(tmp_path):
    p, F1, F2 = _table(tmp_path)
    r = ThermalRecoil(p, masses={"DIMORPHOS": 2 * M2})
    t = T[1]
    a1, a2 = 1e-3 * F1[1] / M1, 1e-3 * F2[1] / (2 * M2)
    didymos = SimpleNamespace(spice_id=-658030, name="DIDYMOS")
    bary = SimpleNamespace(spice_id=2065803, name="DIDYMOS_BARYCENTER")
    sun = SimpleNamespace(spice_id=10, name="SUN")
    assert np.allclose(r.relative_acceleration("DIMORPHOS", didymos, t), a2 - a1)
    aB = 1e-3 * (F1[1] + F2[1]) / (M1 + 2 * M2)
    assert np.allclose(r.relative_acceleration("DIMORPHOS", bary, t), a2 - aB)
    # relative to the barycenter = m1 / M times the relative acceleration
    assert np.allclose(r.relative_acceleration("DIMORPHOS", bary, t), M1 / (M1 + 2 * M2) * (a2 - a1))
    assert np.allclose(r.relative_acceleration("DIMORPHOS", sun, t), a2)


def test_bad_files(tmp_path):
    p, _, _ = _table(tmp_path, format="something-else")
    with pytest.raises(ThermalRecoil.FormatError):
        ThermalRecoil(p)
    p, _, _ = _table(tmp_path)
    with pytest.raises(ThermalRecoil.BodyError):
        ThermalRecoil(p).force("HERA", T[0])


def test_scarabaeus_model(tmp_path):
    # skips when Scarabaeus is absent or its compiled extension does not match its sources
    # (the package imports its members lazily, so touch them to find out)
    scb = pytest.importorskip("scarabaeus", exc_type=ImportError)
    try:
        scb.CustomDynamicModel, scb.StateDefinition, scb.Frame
    except ImportError as err:
        pytest.skip(f"scarabaeus is not importable: {err}")
    saved = dict(scb.StateDefinition._custom_state_components)
    try:
        p, F1, F2 = _table(tmp_path)
        r = ThermalRecoil(p)
        model = r.dynamic_model()
        didymos = SimpleNamespace(spice_id=-658030, name="DIDYMOS")
        dimorphos = SimpleNamespace(spice_id=-658031, name="DIMORPHOS")
        t = T[2]
        a_rel = 1e-3 * (F2[2] / M2 - F1[2] / M1)

        model._bind(didymos, scb.Frame("J2000"), dimorphos)
        a = model.compute_acceleration(np.zeros(3), {}, t, dimorphos)
        assert np.allclose(a, a_rel, rtol=1e-12, atol=0.0)
        assert not model.depends_on_position and not model.depends_on_velocity

        # a proxy object propagated in its place, in the ecliptic frame
        eclip = r.dynamic_model(name="ThermalRecoilEcl", target="DIMORPHOS", scale_parameter=None)
        proxy = SimpleNamespace(spice_id=-999, name="PROXY")
        eclip._bind(didymos, scb.Frame("ECLIPJ2000"), proxy)
        b = eclip.compute_acceleration(np.zeros(3), {}, t, proxy)
        R = scb.SpiceManager.get_xfrm("J2000", "ECLIPJ2000", t)
        assert np.allclose(b, R @ a_rel, rtol=1e-12, atol=0.0)
    finally:
        scb.StateDefinition._custom_state_components.clear()
        scb.StateDefinition._custom_state_components.update(saved)
