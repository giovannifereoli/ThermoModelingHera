"""
Thermal-infrared radiation pressure of Didymos and Dimorphos on a spacecraft, for Scarabaeus (SCB).

Reads the ``scb_infrared.json`` file that ``scripts/run_tpm.jl`` writes for each run (format
``didymos-tpm-infrared``, version 1) and the ``scb_infrared_<body>.f32`` files it names. They hold
the infrared exitance of every face of both shape models at every epoch of the product window,
the face geometry, and the position and attitude of each body. From them, :class:`InfraredPressure`
evaluates the irradiance at any point near the system and turns it into a
:class:`scarabaeus.CustomDynamicModel` for the propagated spacecraft.

.. code-block:: python

    import scarabaeus as scb
    from infrared import InfraredPressure          # scb/ on sys.path

    ir = InfraredPressure("output/hera_ops/scb_infrared.json")
    model = ir.dynamic_model(area_m2=12.0, cr=1.0)     # km/s^2, depends on position
    force_model = scb.ForceModelTranslation(primary_body=hera, custom_models=[model])

**Field.** Each face ``j`` is a small Lambertian emitter of exitance ``M_j`` [W/m^2] and area
``A_j``. At the point ``p`` its irradiance is ``M_j A_j cos(theta_j) / (pi rho_j^2)`` along
``s_j = (p - c_j) / rho_j``, counted when the face looks at the point (``cos(theta_j) > 0``).
The sum over the faces of both bodies is the irradiance vector ``E`` [W/m^2], pointing away from
the bodies. Faces hidden by other faces or by the other body are counted too (exact for a convex
body), and each face is treated as a point, which holds many face sizes (~20 m for the Hera
shapes) away from the surface.

**Pressure.** The spacecraft is a cannonball of cross-section ``A`` and infrared radiation
pressure coefficient ``C_R`` (1 for an absorbing surface, up to 2 for a mirror), so
``a = C_R A E / (m c)``. For a plate model, use :meth:`InfraredPressure.irradiance` and apply
the plates' infrared optical properties to ``E``.

**Time.** Exitance and body centres are interpolated linearly between the TPM steps; each body's
attitude turns at a constant rate between consecutive epochs (exact for a uniform spin). Epochs
outside the window raise :class:`InfraredPressure.EpochError` unless ``outside="zero"``.

**Origin.** Positions are relative to the propagation origin, which must be one of the two bodies
or the system barycenter; the barycenter is placed with the masses of the file (or ``masses``).
"""

import json
import os

import numpy as np

from thermal_recoil import BARYCENTER_NAMES

FORMAT = "didymos-tpm-infrared"
FORMAT_VERSION = 1
C_LIGHT = 299792458.0  # m/s


def _log_so3(R):
    """Rotation vectors of the rotation matrices ``R`` (..., 3, 3), angles below 180 deg."""
    cos = np.clip((np.trace(R, axis1=-2, axis2=-1) - 1.0) / 2.0, -1.0, 1.0)
    th = np.arccos(cos)
    w = np.stack([R[..., 2, 1] - R[..., 1, 2], R[..., 0, 2] - R[..., 2, 0], R[..., 1, 0] - R[..., 0, 1]], -1)
    s = np.sin(th)
    f = np.where(th < 1e-8, 0.5, th / (2.0 * np.where(th < 1e-8, 1.0, s)))
    return f[..., None] * w, th


def _exp_so3(v):
    """Rotation matrix of the rotation vector ``v`` (3,)."""
    th = float(np.linalg.norm(v))
    K = np.array([[0.0, -v[2], v[1]], [v[2], 0.0, -v[0]], [-v[1], v[0], 0.0]])
    if th < 1e-12:
        return np.eye(3) + K
    K /= th
    return np.eye(3) + np.sin(th) * K + (1.0 - np.cos(th)) * (K @ K)


class InfraredPressure:
    """
    Thermal-infrared field of the Didymos binary and its radiation pressure on a spacecraft.

    Parameters
    ----------
    path : str
        ``scb_infrared.json`` written by ``scripts/run_tpm.jl``; the ``.f32`` files it names must
        sit next to it.
    masses : dict, optional
        Mass override [kg] per body, keyed by SPICE name or NAIF id, used to place the system
        barycenter. Bodies not listed keep the mass stored in the file.
    outside : {"raise", "zero"}, optional
        Behaviour at epochs outside the window: raise :class:`EpochError` (default) or return a
        zero irradiance.

    Attributes
    ----------
    epochs : numpy.ndarray
        ``(n,)`` TDB seconds past J2000.
    frame : str
        Inertial frame of positions, centres and irradiance (``J2000``).
    bodies : list of str
        SPICE names of the emitting bodies.
    reference : dict or None
        The run's reference trajectory, when it has one: ``spacecraft`` (name), ``position``
        ``(n, 3)`` [m] relative to :attr:`reference_body`, ``irradiance`` ``{body: (n, 3)}`` [W/m^2]
        as computed by the TPM pipeline, ``solar_irradiance`` ``(n,)`` [W/m^2].
    reference_body : str
        Body the stored centres are relative to (the primary).
    metadata : dict
        The file's metadata block.
    """

    class FormatError(ValueError):
        """Raised when the file is not a ``didymos-tpm-infrared`` file of a supported version."""

    class EpochError(ValueError):
        """Raised when an epoch lies outside the window and ``outside="raise"``."""

    class BodyError(KeyError):
        """Raised when a body is not in the file."""

    class OriginError(ValueError):
        """Raised when the propagation origin is not one of the bodies or the system barycenter."""

    def __init__(self, path, masses=None, outside="raise"):
        if outside not in ("raise", "zero"):
            raise ValueError(f"outside must be 'raise' or 'zero', not {outside!r}")
        self.path = os.fspath(path)
        self.outside = outside
        with open(self.path) as f:
            doc = json.load(f)
        if doc.get("format") != FORMAT or doc.get("format_version") != FORMAT_VERSION:
            raise self.FormatError(
                f"{self.path}: expected format {FORMAT!r} v{FORMAT_VERSION}, found "
                f"{doc.get('format')!r} v{doc.get('format_version')}")
        ep = doc["epochs"]
        if (ep.get("system"), ep.get("units"), ep.get("reference")) != ("TDB", "s", "J2000"):
            raise self.FormatError(f"{self.path}: epochs must be TDB seconds past J2000, found {ep}")
        self.epochs = np.asarray(ep["values"], float)
        n = self.epochs.size
        if self.epochs.ndim != 1 or n < 2 or np.any(np.diff(self.epochs) <= 0.0):
            raise self.FormatError(f"{self.path}: epochs must be a strictly increasing list")
        self.frame = doc["frame"]
        self.metadata = doc.get("metadata", {})

        here = os.path.dirname(os.path.abspath(self.path))
        self._alias, self._mass, self._body = {}, {}, {}
        refs = set()
        for name, b in doc["bodies"].items():
            key = name.upper()
            self._alias[key] = key
            self._alias[str(b["naif_id"])] = key
            where = f"{self.path}: {name}"
            fc = b["faces"]
            if fc["units"] != "m" or fc["areas"]["units"] != "m^2":
                raise self.FormatError(f"{where}.faces: units {fc['units']!r} / {fc['areas']['units']!r}, expected m / m^2")
            c = np.asarray(fc["centers"], float)
            nrm = np.asarray(fc["normals"], float)
            A = np.asarray(fc["areas"]["values"], float)
            nf = int(b["n_faces"])
            if c.shape != (nf, 3) or nrm.shape != (nf, 3) or A.shape != (nf,):
                raise self.FormatError(f"{where}.faces: shapes {c.shape}, {nrm.shape}, {A.shape} for {nf} faces")
            ex = b["exitance"]
            if (ex["dtype"], ex["byte_order"], ex["units"]) != ("float32", "little", "W/m^2") \
                    or list(ex["shape"]) != [n, nf]:
                raise self.FormatError(f"{where}.exitance: {ex}, expected float32 little W/m^2 of shape [{n}, {nf}]")
            fpath = os.path.join(here, ex["file"])
            if not os.path.exists(fpath):
                raise self.FormatError(
                    f"{fpath} is missing: the exitance files are not in git; rerun "
                    f"scripts/run_tpm.jl for this configuration to write them")
            M = np.fromfile(fpath, dtype="<f4")
            if M.size != n * nf:
                raise self.FormatError(f"{fpath}: {M.size} values, expected {n} x {nf}")
            ctr = b["center"]
            r = np.asarray(ctr["values"], float)
            rot = b["rotation_to_inertial"]
            R = np.asarray(rot["values"], float)
            if ctr["units"] != "m" or ctr["frame"] != self.frame or r.shape != (n, 3):
                raise self.FormatError(f"{where}.center: units {ctr['units']!r}, frame {ctr['frame']!r}, shape {r.shape}")
            if rot["to"] != self.frame or R.shape != (n, 3, 3):
                raise self.FormatError(f"{where}.rotation_to_inertial: to {rot['to']!r}, shape {R.shape}")
            step, angle = _log_so3(np.einsum("kji,kjl->kil", R[:-1], R[1:]))  # R_k^T R_{k+1}
            if np.any(angle > np.pi / 2):
                raise self.FormatError(f"{where}: the attitude turns {np.degrees(angle.max()):.0f} deg in one "
                                       "step; the time step is too coarse to interpolate it")
            if b["mass"]["units"] != "kg":
                raise self.FormatError(f"{where}.mass: units {b['mass']['units']!r}, expected 'kg'")
            refs.add(ctr["relative_to"].upper())
            self._mass[key] = float(b["mass"]["value"])
            self._body[key] = dict(c=c, n=nrm, A=A, M=M.reshape(n, nf), r=r, R=R, step=step,
                                   frame=b["body_fixed_frame"])
        self.bodies = sorted(self._body)
        if len(refs) != 1 or next(iter(refs)) not in self._body:
            raise self.FormatError(f"{self.path}: body centres must be relative to one of the bodies, found {refs}")
        self.reference_body = refs.pop()
        for k, m in (masses or {}).items():
            self._mass[self._key(k)] = float(m)

        self.reference = None
        rt = doc.get("reference_trajectory")
        if rt is not None:
            self.reference = dict(
                spacecraft=rt["spacecraft"],
                position=np.asarray(rt["position"]["values"], float),
                irradiance={k.upper(): np.asarray(v, float) for k, v in rt["irradiance"]["values"].items()},
                solar_irradiance=np.asarray(rt["solar_irradiance"]["values"], float))
        self._cache_epoch, self._cache = None, None

    # ------------------------------------------------------------------ lookup
    def _key(self, body):
        """SPICE name of `body`: a name, a NAIF id, or an object with ``spice_id``/``name``."""
        for c in [getattr(body, a) for a in ("spice_id", "name") if hasattr(body, a)] + [body]:
            k = str(c).strip().upper()
            if k in self._alias:
                return self._alias[k]
        raise self.BodyError(f"{body!r} is not in {self.path} (bodies: {', '.join(self.bodies)})")

    def mass(self, body):
        """Mass of `body` [kg] (used to place the system barycenter)."""
        return self._mass[self._key(body)]

    @property
    def window(self):
        """(first, last) epoch, TDB seconds past J2000."""
        return float(self.epochs[0]), float(self.epochs[-1])

    def _check_epoch(self, epoch):
        t = float(epoch)
        t0, t1 = self.window
        if t0 <= t <= t1:
            return True
        if self.outside == "zero":
            return False
        raise self.EpochError(
            f"epoch {t:.3f} s TDB is outside the infrared window [{t0:.3f}, {t1:.3f}] ({self.path}); "
            "extend the TPM run or pass outside='zero'")

    def _state(self, epoch):
        """Per body: exitance (n_faces,), body-fixed -> inertial rotation, centre [m], at `epoch`."""
        t = float(epoch)
        if t == self._cache_epoch:
            return self._cache
        i = int(np.clip(np.searchsorted(self.epochs, t, side="right") - 1, 0, self.epochs.size - 2))
        w = (t - self.epochs[i]) / (self.epochs[i + 1] - self.epochs[i])
        out = {}
        for k, b in self._body.items():
            M = (1.0 - w) * b["M"][i].astype(float) + w * b["M"][i + 1].astype(float)
            R = b["R"][i] @ _exp_so3(w * b["step"][i])
            r = (1.0 - w) * b["r"][i] + w * b["r"][i + 1]
            out[k] = (M, R, r)
        self._cache_epoch, self._cache = t, out
        return out

    def _origin_offset(self, origin, state):
        """Position of `origin` relative to :attr:`reference_body` [m]."""
        try:
            return state[self._key(origin)][2]
        except self.BodyError:
            pass
        names = {str(getattr(origin, a, "")).strip().upper() for a in ("spice_id", "name")}
        names.add(str(origin).strip().upper())
        if names & BARYCENTER_NAMES:
            m = np.array([self._mass[k] for k in self.bodies])
            r = np.array([state[k][2] for k in self.bodies])
            return m @ r / m.sum()
        raise self.OriginError(
            f"origin {origin!r}: the infrared field is placed relative to "
            f"{', '.join(self.bodies)} or the system barycenter; propagate about one of them")

    # --------------------------------------------------------------- physics
    def irradiance(self, epoch, position, origin=None, bodies=None):
        """
        Infrared irradiance vector at a point [W/m^2], in :attr:`frame`, shape (3,).

        Parameters
        ----------
        epoch : float
            TDB seconds past J2000.
        position : array_like
            ``(3,)`` position of the point relative to `origin` [km], in :attr:`frame`.
        origin : str, int or object, optional
            One of the bodies or the system barycenter (name, NAIF id, or an object with
            ``spice_id``/``name``). Default: :attr:`reference_body`.
        bodies : iterable, optional
            Emitting bodies to include. Default: all.
        """
        if not self._check_epoch(epoch):
            return np.zeros(3)
        st = self._state(epoch)
        P = 1e3 * np.asarray(position, float) + self._origin_offset(
            self.reference_body if origin is None else origin, st)
        E = np.zeros(3)
        for k in (self.bodies if bodies is None else [self._key(b) for b in bodies]):
            b = self._body[k]
            M, R, r = st[k]
            d = (R.T @ (P - r)) - b["c"]
            cosr = np.einsum("ij,ij->i", b["n"], d)  # rho cos(theta)
            sel = cosr > 0.0
            d, cosr = d[sel], cosr[sel]
            rho2 = np.einsum("ij,ij->i", d, d)
            w = M[sel] * b["A"][sel] * cosr / (np.pi * rho2 * rho2)
            E += R @ (w @ d)
        return E

    def acceleration(self, epoch, position, origin, area_m2, mass_kg, cr=1.0, bodies=None):
        """
        Infrared radiation-pressure acceleration of a cannonball spacecraft [km/s^2], in :attr:`frame`:
        ``cr * area_m2 * E / (mass_kg * c)``, with ``E`` from :meth:`irradiance`.
        """
        E = self.irradiance(epoch, position, origin, bodies)
        return 1e-3 * cr * float(area_m2) * E / (float(mass_kg) * C_LIGHT)

    # ----------------------------------------------------------------- SCB
    def dynamic_model(self, area_m2, cr=1.0, name="AsteroidInfrared", scale_parameter="infrared_scale",
                      mass_kg=None, bodies=None, rotation=None):
        """
        The infrared pressure as a :class:`scarabaeus.CustomDynamicModel` on the propagated spacecraft.

        Parameters
        ----------
        area_m2 : float
            Cross-section the spacecraft shows to the infrared [m^2].
        cr : float, optional
            Infrared radiation-pressure coefficient (1: absorbing, 2: mirror). Default 1.
        name : str, optional
            Model name (unique among the active force models).
        scale_parameter : str or None, optional
            Name of a scalar :class:`scarabaeus.CustomParameter` (default 1) multiplying the
            acceleration, estimable by adding it to the state definition. ``None``: no parameter.
        mass_kg : float, optional
            Spacecraft mass [kg]. Default: the spacecraft's mass profile at each epoch.
        bodies : iterable, optional
            Emitting bodies to include. Default: all.
        rotation : callable, optional
            ``rotation(frame_from, frame_to, epoch) -> (3, 3)``, used when the propagation frame
            differs from :attr:`frame`. Default: ``scb.SpiceManager.get_xfrm``.

        Returns
        -------
        scarabaeus.CustomDynamicModel
            Acceleration in km/s^2 in the propagation frame. It depends on position; Scarabaeus
            takes its position partials by central finite differences.
        """
        import scarabaeus as scb

        rot = rotation or scb.SpiceManager.get_xfrm
        src = self.frame

        def accel(position, epoch, params, origin, frame, mass):
            m = mass_kg if mass_kg is not None else mass
            if m is None:
                raise ValueError(f"{name}: the spacecraft has no mass profile; pass mass_kg to dynamic_model")
            dst = getattr(frame, "name", frame)
            turn = dst is not None and str(dst).upper() != src.upper()
            p = np.asarray(position, float)
            if turn:
                p = np.asarray(rot(str(dst), src, float(epoch)), float) @ p
            a = self.acceleration(epoch, p, origin, area_m2, m, cr, bodies)
            if scale_parameter is not None:
                a = float(np.ravel(params[scale_parameter])[0]) * a
            if turn:
                a = np.asarray(rot(src, str(dst), float(epoch)), float) @ a
            return a

        params = [] if scale_parameter is None else [scb.CustomParameter(scale_parameter, default=1.0)]
        return scb.CustomDynamicModel(name, accel, parameters=params,
                                      depends_on_position=True, depends_on_velocity=False)

    def __repr__(self):
        t0, t1 = self.window
        faces = ", ".join(f"{k} {self._body[k]['A'].size} faces" for k in self.bodies)
        return (f"InfraredPressure({os.path.basename(self.path)}: {self.epochs.size} epochs "
                f"[{t0:.1f}, {t1:.1f}] s TDB, frame {self.frame}; {faces})")
