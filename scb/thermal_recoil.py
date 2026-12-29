"""
Thermal recoil of Didymos and Dimorphos as a Scarabaeus (SCB) force model.

Reads the ``scb_thermal_recoil.json`` file that ``scripts/run_tpm.jl`` writes for each run
(format ``didymos-tpm-scb``, version 1) and turns it into a
:class:`scarabaeus.CustomDynamicModel`, so the thermal force of the binary TPM enters a
Scarabaeus propagation next to the built-in force models, with an optional estimable scale
factor.

.. code-block:: python

    import scarabaeus as scb
    from thermal_recoil import ThermalRecoil      # scb/ on sys.path

    recoil = ThermalRecoil("output/hera_ops/scb_thermal_recoil.json")
    model = recoil.dynamic_model(target="DIMORPHOS")     # km/s^2, origin term included
    force_model = scb.ForceModelTranslation(primary_body=dimorphos, custom_models=[model])

The file stores, for each body, the net thermal force [N] and torque [N m] in the inertial
frame (``J2000``) and in the body-fixed frame at every epoch (TDB seconds past J2000) of the
product window. Values are interpolated linearly in time; epochs outside the table raise
:class:`ThermalRecoil.EpochError` (no extrapolation) unless ``outside="zero"``.

Acceleration of a body: ``a = F / m`` with the mass stored in the file (bulk density times
shape volume, or the configured mass) unless overridden. When the propagation origin is the
other body of the binary, the origin's own thermal acceleration is subtracted (the indirect
term), so the propagated relative motion feels ``a_2 - a_1``; for the system barycenter the
subtracted term is ``(F_1 + F_2) / (m_1 + m_2)``. For any other origin (Sun, SSB, ...) the
body's acceleration is used as is.
"""

import json
import os

import numpy as np

FORMAT = "didymos-tpm-scb"
FORMAT_VERSION = 1
# Names and NAIF id of the system barycenter in the Hera frames kernel (hera_v16.tf)
BARYCENTER_NAMES = {"DIDYMOS_BARYCENTER", "DIDYMOS_BC", "DIDYMOS BARYCENTER", "2065803"}


class ThermalRecoil:
    """
    Tabulated thermal force and torque of the Didymos binary.

    Parameters
    ----------
    path : str
        ``scb_thermal_recoil.json`` written by ``scripts/run_tpm.jl``.
    masses : dict, optional
        Mass override [kg] per body, keyed by SPICE name or NAIF id, e.g.
        ``{"DIMORPHOS": 4.3e9}``. Bodies not listed keep the mass stored in the file.
    outside : {"raise", "zero"}, optional
        Behaviour at epochs outside the table: raise :class:`EpochError` (default) or
        return zero force.

    Attributes
    ----------
    epochs : numpy.ndarray
        ``(n,)`` TDB seconds past J2000.
    frame : str
        Inertial frame of the stored force and torque (``J2000``).
    bodies : list of str
        SPICE names of the bodies in the file.
    volume_centroid : dict
        Volume centroid of each shape model in its body-fixed frame [m] (when the file has it).
    metadata : dict
        The file's metadata block (TPM version, kernels, flags, convergence, ...).
    """

    class FormatError(ValueError):
        """Raised when the file is not a ``didymos-tpm-scb`` file of a supported version."""

    class EpochError(ValueError):
        """Raised when an epoch lies outside the tabulated window and ``outside="raise"``."""

    class BodyError(KeyError):
        """Raised when a body is not in the file."""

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
        if self.epochs.ndim != 1 or self.epochs.size < 2 or np.any(np.diff(self.epochs) <= 0.0):
            raise self.FormatError(f"{self.path}: epochs must be a strictly increasing list")
        self.metadata = doc["metadata"]

        self._force, self._torque, self._force_bf, self._mass = {}, {}, {}, {}
        self._torque_c, self.volume_centroid = {}, {}
        self._alias, self.body_fixed_frame, frames = {}, {}, set()
        for name, b in doc["bodies"].items():
            key = name.upper()
            self._alias[key] = key
            self._alias[str(b["naif_id"])] = key
            for q, store, unit in (("force", self._force, "N"), ("torque", self._torque, "N*m"),
                                   ("force_body_fixed", self._force_bf, "N")):
                block = b[q]
                if block["units"] != unit:
                    raise self.FormatError(f"{name}.{q}: units {block['units']!r}, expected {unit!r}")
                v = np.asarray(block["values"], float)
                if v.shape != (self.epochs.size, 3):
                    raise self.FormatError(f"{name}.{q}: shape {v.shape}, expected ({self.epochs.size}, 3)")
                store[key] = v
            frames.update({b["force"]["frame"], b["torque"]["frame"]})
            if "torque_about_centroid" in b:  # optional block (absent in files of older runs)
                block = b["torque_about_centroid"]
                v = np.asarray(block["values"], float)
                if block["units"] != "N*m" or v.shape != (self.epochs.size, 3):
                    raise self.FormatError(f"{name}.torque_about_centroid: units {block['units']!r}, shape {v.shape}")
                frames.add(block["frame"])
                self._torque_c[key] = v
                self.volume_centroid[key] = np.asarray(b["volume_centroid"]["value"], float)
            if b["mass"]["units"] != "kg":
                raise self.FormatError(f"{name}.mass: units {b['mass']['units']!r}, expected 'kg'")
            self._mass[key] = float(b["mass"]["value"])
            self.body_fixed_frame[key] = b["body_fixed_frame"]
        if len(frames) != 1:
            raise self.FormatError(f"{self.path}: force and torque must share one inertial frame, found {frames}")
        self.frame = frames.pop()
        self.bodies = sorted(self._force)
        for k, m in (masses or {}).items():
            self._mass[self._key(k)] = float(m)

    # ------------------------------------------------------------------ lookup
    def _key(self, body):
        """SPICE name of `body`: a name, a NAIF id, or an object with ``spice_id``/``name``."""
        cands = []
        for attr in ("spice_id", "name"):
            if hasattr(body, attr):
                cands.append(getattr(body, attr))
        cands.append(body)
        for c in cands:
            k = str(c).strip().upper()
            if k in self._alias:
                return self._alias[k]
        raise self.BodyError(f"{body!r} is not in {self.path} (bodies: {', '.join(self.bodies)})")

    def mass(self, body):
        """Mass of `body` [kg]."""
        return self._mass[self._key(body)]

    @property
    def window(self):
        """(first, last) tabulated epoch, TDB seconds past J2000."""
        return float(self.epochs[0]), float(self.epochs[-1])

    def _interp(self, table, epoch):
        t = float(epoch)
        t0, t1 = self.window
        if not t0 <= t <= t1:
            if self.outside == "zero":
                return np.zeros(3)
            raise self.EpochError(
                f"epoch {t:.3f} s TDB is outside the thermal-recoil table [{t0:.3f}, {t1:.3f}] "
                f"({self.path}); extend the TPM run or pass outside='zero'")
        i = int(np.clip(np.searchsorted(self.epochs, t, side="right") - 1, 0, self.epochs.size - 2))
        w = (t - self.epochs[i]) / (self.epochs[i + 1] - self.epochs[i])
        return (1.0 - w) * table[i] + w * table[i + 1]

    # --------------------------------------------------------------- physics
    def force(self, body, epoch):
        """Thermal force on `body` at `epoch` [N], in :attr:`frame`, shape (3,)."""
        return self._interp(self._force[self._key(body)], epoch)

    def torque(self, body, epoch, about="origin"):
        """
        Thermal torque on `body` at `epoch` [N m], in :attr:`frame`.

        Parameters
        ----------
        about : {"origin", "centroid"}, optional
            Reference point: the origin of the body-fixed frame (the SPICE body centre), or the
            volume centroid of the shape model (the centre of mass for a uniform density, see
            :attr:`volume_centroid`). They differ by ``c x F``; for the Didymos SPC v003 model
            ``|c|`` = 57 m, which changes the torque several-fold. Use the point the spin
            dynamics are written about.
        """
        k = self._key(body)
        if about == "origin":
            return self._interp(self._torque[k], epoch)
        if about == "centroid":
            if k not in self._torque_c:
                raise self.FormatError(f"{self.path} has no torque about the centroid for {k} (older run)")
            return self._interp(self._torque_c[k], epoch)
        raise ValueError(f"about must be 'origin' or 'centroid', not {about!r}")

    def force_body_fixed(self, body, epoch):
        """Thermal force on `body` in its body-fixed frame (:attr:`body_fixed_frame`) [N]."""
        return self._interp(self._force_bf[self._key(body)], epoch)

    def acceleration(self, body, epoch):
        """Thermal acceleration of `body`, ``F / m`` [km/s^2], in :attr:`frame`."""
        k = self._key(body)
        return 1e-3 * self._interp(self._force[k], epoch) / self._mass[k]

    def origin_acceleration(self, origin, epoch):
        """
        Thermal acceleration of the propagation origin [km/s^2], in :attr:`frame`: that of
        the body if `origin` is one of the two bodies, the mass-weighted mean for the system
        barycenter, zero otherwise.
        """
        if origin is None:
            return np.zeros(3)
        try:
            return self.acceleration(origin, epoch)
        except self.BodyError:
            pass
        names = {str(getattr(origin, a, "")).strip().upper() for a in ("spice_id", "name")}
        names.add(str(origin).strip().upper())
        if names & BARYCENTER_NAMES:
            F = sum(self.force(b, epoch) for b in self.bodies)
            M = sum(self._mass[b] for b in self.bodies)
            return 1e-3 * F / M
        return np.zeros(3)

    def relative_acceleration(self, body, origin, epoch):
        """Thermal acceleration of `body` relative to `origin` [km/s^2], in :attr:`frame`."""
        return self.acceleration(body, epoch) - self.origin_acceleration(origin, epoch)

    # ----------------------------------------------------------------- SCB
    def dynamic_model(self, name="ThermalRecoil", target=None, scale_parameter="thermal_recoil_scale",
                      include_origin_term=True, rotation=None):
        """
        The table as a :class:`scarabaeus.CustomDynamicModel`.

        Parameters
        ----------
        name : str, optional
            Model name (unique among the active force models).
        target : str or int, optional
            Body whose thermal acceleration is applied. Default: the propagated body
            itself, looked up by its ``spice_id`` (then ``name``); give it when the
            propagated object is a proxy with another id.
        scale_parameter : str or None, optional
            Name of a scalar :class:`scarabaeus.CustomParameter` (default 1) that multiplies
            the acceleration, estimable by adding it to the state definition. ``None``: no
            parameter.
        include_origin_term : bool, optional
            Subtract the origin's thermal acceleration (see :meth:`origin_acceleration`).
        rotation : callable, optional
            ``rotation(frame_from, frame_to, epoch) -> (3, 3)``, used when the propagation
            frame differs from :attr:`frame`. Default: ``scb.SpiceManager.get_xfrm``.

        Returns
        -------
        scarabaeus.CustomDynamicModel
            Acceleration in km/s^2 in the propagation frame; no position or velocity
            dependence (the table is a function of time only).
        """
        import scarabaeus as scb

        if target is not None:
            target = self._key(target)
        rot = rotation or scb.SpiceManager.get_xfrm
        src = self.frame

        def accel(epoch, params, body, origin, frame):
            k = target or self._key(body)
            a = self.acceleration(k, epoch)
            if include_origin_term:
                a = a - self.origin_acceleration(origin, epoch)
            if scale_parameter is not None:
                a = float(np.ravel(params[scale_parameter])[0]) * a
            dst = getattr(frame, "name", frame)
            if dst is not None and str(dst).upper() != src.upper():
                a = np.asarray(rot(src, str(dst), float(epoch)), float) @ a
            return a

        params = [] if scale_parameter is None else [scb.CustomParameter(scale_parameter, default=1.0)]
        return scb.CustomDynamicModel(name, accel, parameters=params,
                                      depends_on_position=False, depends_on_velocity=False)

    def __repr__(self):
        t0, t1 = self.window
        m = ", ".join(f"{b} {self._mass[b]:.4g} kg" for b in self.bodies)
        return (f"ThermalRecoil({os.path.basename(self.path)}: {self.epochs.size} epochs "
                f"[{t0:.1f}, {t1:.1f}] s TDB, frame {self.frame}; {m})")
