"""
Tests of scb/infrared.py on synthetic exports (no TPM run needed), plus a cross-check against the
TPM pipeline's own irradiance when output/hera_ops has been run.

    python -m pytest scb/test_infrared.py          # the Scarabaeus venv also runs the SCB part
"""

import json
import os
import sys
from types import SimpleNamespace

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from infrared import C_LIGHT, InfraredPressure  # noqa: E402

M1, M2 = 5.0e11, 4.0e9  # kg
T0, DT = 8.2e8, 100.0  # s TDB


def icosphere(radius, level=3):
    """Outward-oriented triangulated sphere: face centres, unit normals, areas."""
    t = (1.0 + 5 ** 0.5) / 2.0
    V = [(-1, t, 0), (1, t, 0), (-1, -t, 0), (1, -t, 0), (0, -1, t), (0, 1, t), (0, -1, -t), (0, 1, -t),
         (t, 0, -1), (t, 0, 1), (-t, 0, -1), (-t, 0, 1)]
    V = [np.array(v, float) / np.linalg.norm(v) for v in V]
    F = [(0, 11, 5), (0, 5, 1), (0, 1, 7), (0, 7, 10), (0, 10, 11), (1, 5, 9), (5, 11, 4), (11, 10, 2),
         (10, 7, 6), (7, 1, 8), (3, 9, 4), (3, 4, 2), (3, 2, 6), (3, 6, 8), (3, 8, 9), (4, 9, 5),
         (2, 4, 11), (6, 2, 10), (8, 6, 7), (9, 8, 1)]
    for _ in range(level):
        cache, G = {}, []

        def mid(a, b):
            k = (min(a, b), max(a, b))
            if k not in cache:
                v = V[a] + V[b]
                V.append(v / np.linalg.norm(v))
                cache[k] = len(V) - 1
            return cache[k]

        for a, b, c in F:
            ab, bc, ca = mid(a, b), mid(b, c), mid(c, a)
            G += [(a, ab, ca), (b, bc, ab), (c, ca, bc), (ab, bc, ca)]
        F = G
    V = radius * np.array(V)
    tri = V[np.array(F)]
    centres = tri.mean(1)
    cr = np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0])
    flip = np.einsum("ij,ij->i", cr, centres) < 0
    cr[flip] *= -1
    nrm = np.linalg.norm(cr, axis=1)
    return centres, cr / nrm[:, None], 0.5 * nrm


def rot_z(deg):
    c, s = np.cos(np.radians(deg)), np.sin(np.radians(deg))
    return np.array([[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]])


def write_export(tmp_path, bodies, n_epochs=3, reference=None, **over):
    """bodies: {name: dict(naif, radius, M (n, nf), centre (n, 3) m, R (n, 3, 3), mass)}"""
    doc_b = {}
    for name, b in bodies.items():
        c, n, A = icosphere(b["radius"])
        M = np.asarray(b["M"](c), np.float32) if callable(b["M"]) else np.asarray(b["M"], np.float32)
        file = f"scb_infrared_{name.lower()}.f32"
        M.astype("<f4").tofile(tmp_path / file)
        doc_b[name] = {
            "naif_id": b["naif"], "body_fixed_frame": f"{name}_FIXED",
            "mass": {"value": b["mass"], "units": "kg", "source": "test"},
            "shape_model": "icosphere", "n_faces": len(A),
            "faces": {"frame": f"{name}_FIXED", "units": "m", "centers": c.tolist(), "normals": n.tolist(),
                      "areas": {"units": "m^2", "values": A.tolist()}},
            "exitance": {"file": file, "dtype": "float32", "byte_order": "little", "shape": [n_epochs, len(A)],
                         "layout": "row-major (epoch, face)", "units": "W/m^2"},
            "center": {"frame": "J2000", "units": "m", "relative_to": "DIDYMOS",
                       "values": np.asarray(b["centre"], float).tolist()},
            "rotation_to_inertial": {"from": f"{name}_FIXED", "to": "J2000", "values": np.asarray(b["R"]).tolist()},
        }
    doc = {"format": "didymos-tpm-infrared", "format_version": 1, "metadata": {}, "frame": "J2000",
           "epochs": {"system": "TDB", "units": "s", "reference": "J2000",
                      "values": (T0 + DT * np.arange(n_epochs)).tolist()},
           "bodies": doc_b}
    if reference is not None:
        doc["reference_trajectory"] = reference
    doc.update(over)
    p = tmp_path / "scb_infrared.json"
    p.write_text(json.dumps(doc))
    return p


def sphere(name="DIDYMOS", naif=-658030, radius=400.0, M0=400.0, n=3, centre=(0.0, 0.0, 0.0), mass=M1):
    nf = len(icosphere(radius)[2])
    return {name: dict(naif=naif, radius=radius, M=np.full((n, nf), M0), centre=np.tile(centre, (n, 1)),
                       R=np.tile(np.eye(3), (n, 1, 1)), mass=mass)}


def direct(P, c, n, A, M, R, r):
    """Independent straight-loop sum of the facet field (test reference)."""
    E = np.zeros(3)
    p = R.T @ (np.asarray(P, float) - r)
    for j in range(len(A)):
        d = p - c[j]
        rho = np.linalg.norm(d)
        cos = n[j] @ d / rho
        if cos > 0:
            E += M[j] * A[j] * cos / (np.pi * rho**2) * d / rho
    return R @ E


def test_uniform_sphere_matches_point_source(tmp_path):
    R, M0 = 400.0, 400.0
    ir = InfraredPressure(write_export(tmp_path, sphere(radius=R, M0=M0)))
    c, n, A = icosphere(R)
    # a uniform Lambertian sphere irradiates like M0 (R_eq / r)^2, R_eq from the facets' projected area
    R_eq = np.sqrt(A.sum() / (4 * np.pi))
    for r in (3 * R, 10 * R):
        for u in ([1, 0, 0], [0.3, -0.5, 0.8], [0, 0, -1]):
            u = np.asarray(u, float) / np.linalg.norm(u)
            E = ir.irradiance(T0 + 50.0, r * u / 1e3)
            assert np.linalg.norm(E) == pytest.approx(M0 * (R_eq / r) ** 2, rel=3e-3)
            assert np.arccos(np.clip(E @ u / np.linalg.norm(E), -1, 1)) < 1e-2  # radial, outward


def test_attitude_and_exitance_interpolation(tmp_path):
    R = 400.0
    c, n, A = icosphere(R)
    hot = (c[:, 0] > 0).astype(float)  # body-fixed hot hemisphere (+x)
    Ms = np.array([300.0 * hot, 600.0 * hot, 900.0 * hot])
    rots = np.array([rot_z(0.0), rot_z(60.0), rot_z(120.0)])  # 60 deg per step about z
    b = {"DIDYMOS": dict(naif=-658030, radius=R, M=Ms, centre=np.zeros((3, 3)), R=rots, mass=M1)}
    ir = InfraredPressure(write_export(tmp_path, b))
    P = np.array([2500.0, 900.0, -400.0])
    for w, deg, scale in ((0.0, 0.0, 300.0), (0.5, 30.0, 450.0), (0.25, 15.0, 375.0), (1.5, 90.0, 750.0)):
        E = ir.irradiance(T0 + w * DT, P / 1e3)
        ref = direct(P, c, n, A, scale * hot, rot_z(deg), np.zeros(3))
        assert np.allclose(E, ref, rtol=1e-12, atol=1e-15)


def test_origins_and_body_selection(tmp_path):
    rB = np.array([1200.0, 0.0, 0.0])
    b = sphere(radius=380.0, M0=400.0)
    b.update(sphere("DIMORPHOS", -658031, radius=80.0, M0=350.0, centre=rB, mass=M2))
    ir = InfraredPressure(write_export(tmp_path, b))
    t = T0 + 120.0
    P = np.array([5000.0, -3000.0, 1000.0])  # m, relative to Didymos
    E = ir.irradiance(t, P / 1e3, "DIDYMOS")
    assert np.allclose(ir.irradiance(t, (P - rB) / 1e3, "DIMORPHOS"), E, rtol=1e-13)
    assert np.allclose(ir.irradiance(t, (P - rB) / 1e3, SimpleNamespace(spice_id=-658031, name="x")), E, rtol=1e-13)
    bc = M2 / (M1 + M2) * rB
    assert np.allclose(ir.irradiance(t, (P - bc) / 1e3, "DIDYMOS_BARYCENTER"), E, rtol=1e-13)
    assert np.allclose(ir.irradiance(t, (P - bc) / 1e3, 2065803), E, rtol=1e-13)
    parts = ir.irradiance(t, P / 1e3, bodies=["DIDYMOS"]) + ir.irradiance(t, P / 1e3, bodies=[-658031])
    assert np.allclose(parts, E, rtol=1e-13)
    # a heavier Dimorphos moves the barycenter, and the same offset position moves with it
    heavy = InfraredPressure(ir.path, masses={"DIMORPHOS": 4 * M2})
    bc4 = 4 * M2 / (M1 + 4 * M2) * rB
    assert np.allclose(heavy.irradiance(t, (P - bc4) / 1e3, "DIDYMOS_BC"), E, rtol=1e-13)
    with pytest.raises(InfraredPressure.OriginError):
        ir.irradiance(t, P / 1e3, "SUN")


def test_acceleration(tmp_path):
    ir = InfraredPressure(write_export(tmp_path, sphere()))
    t, p = T0 + 10.0, np.array([4.0, 1.0, 0.5])
    E = ir.irradiance(t, p)
    a = ir.acceleration(t, p, "DIDYMOS", area_m2=12.0, mass_kg=1100.0, cr=1.3)
    assert np.allclose(a, 1e-3 * 1.3 * 12.0 * E / (1100.0 * C_LIGHT), rtol=1e-14)


def test_outside_window_and_bad_files(tmp_path):
    p = write_export(tmp_path, sphere())
    ir = InfraredPressure(p)
    with pytest.raises(InfraredPressure.EpochError):
        ir.irradiance(T0 - 1.0, [5.0, 0, 0])
    assert np.all(InfraredPressure(p, outside="zero").irradiance(T0 + 1e4, [5.0, 0, 0]) == 0.0)
    with pytest.raises(InfraredPressure.FormatError):
        InfraredPressure(write_export(tmp_path, sphere(), format="other"))
    # exitance file of the wrong size
    write_export(tmp_path, sphere())
    np.zeros(7, "<f4").tofile(tmp_path / "scb_infrared_didymos.f32")
    with pytest.raises(InfraredPressure.FormatError, match="values, expected"):
        InfraredPressure(p)
    # exitance file missing (not in git): the error says how to get it
    os.remove(tmp_path / "scb_infrared_didymos.f32")
    with pytest.raises(InfraredPressure.FormatError, match="rerun"):
        InfraredPressure(p)
    # an attitude step too large to interpolate
    b = sphere()
    b["DIDYMOS"]["R"] = np.array([rot_z(0.0), rot_z(100.0), rot_z(200.0)])
    with pytest.raises(InfraredPressure.FormatError, match="too coarse"):
        InfraredPressure(write_export(tmp_path, b))


RUN = os.path.join(os.path.dirname(HERE), "output", "hera_ops", "scb_infrared.json")


@pytest.mark.skipif(not os.path.exists(RUN), reason="output/hera_ops has not been run")
def test_pipeline_export_matches_julia():
    # the TPM pipeline evaluates the same field along Hera's reference trajectory
    try:
        ir = InfraredPressure(RUN)
    except InfraredPressure.FormatError as err:
        pytest.skip(str(err))
    if ir.reference is None:
        pytest.skip("the run has no reference trajectory")
    ref = ir.reference
    for k in range(0, ir.epochs.size, 7):
        for b in ir.bodies:
            E = ir.irradiance(ir.epochs[k], ref["position"][k] / 1e3, ir.reference_body, bodies=[b])
            assert np.allclose(E, ref["irradiance"][b][k], rtol=1e-9, atol=0.0)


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
        ir = InfraredPressure(write_export(tmp_path, sphere()))
        didymos = SimpleNamespace(spice_id=-658030, name="DIDYMOS")
        hera = SimpleNamespace(spice_id=-91, name="HERA", mass=lambda epoch: 1100.0)
        t, p = T0 + 30.0, np.array([6.0, -2.0, 1.0])

        model = ir.dynamic_model(area_m2=12.0, cr=1.2)
        model._bind(didymos, scb.Frame("J2000"), hera)
        a = model.compute_acceleration(p, {}, t, hera)
        assert np.allclose(a, ir.acceleration(t, p, "DIDYMOS", 12.0, 1100.0, 1.2), rtol=1e-12, atol=0.0)
        assert model.depends_on_position and not model.depends_on_velocity

        eclip = ir.dynamic_model(area_m2=12.0, name="AsteroidInfraredEcl", scale_parameter=None, mass_kg=900.0)
        eclip._bind(didymos, scb.Frame("ECLIPJ2000"), hera)
        R = scb.SpiceManager.get_xfrm("J2000", "ECLIPJ2000", t)
        b = eclip.compute_acceleration(R @ p, {}, t, hera)
        assert np.allclose(b, R @ ir.acceleration(t, p, "DIDYMOS", 12.0, 900.0), rtol=1e-12, atol=0.0)
    finally:
        scb.StateDefinition._custom_state_components.clear()
        scb.StateDefinition._custom_state_components.update(saved)
