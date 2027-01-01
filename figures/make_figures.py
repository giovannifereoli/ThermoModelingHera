#!/usr/bin/env python3
"""
Figures of one DidymosTPM run, in the shared journal style (figstyle.py at the repository root).

    python3 figures/make_figures.py output/hera_ops                 # -> figures/hera_ops/*.pdf
    python3 figures/make_figures.py output/legacy_2023 --out figures/legacy_2023

Reads only what src/DidymosTPM.jl wrote into the run directory (CSV + run_summary.json) and the
shape OBJs that run_summary.json names; it never re-runs the TPM.

Figures (vector PDF, drawn at printed size; TW = FIG.AIAA_TW = 6.50 in):

    energy_balance.pdf             1.00 TW  absorbed/emitted power and per-rotation energy ratio
    surface_temperature.pdf        1.00 TW  diurnal surface temperature of the stored faces
    subsurface_temperature.pdf     1.00 TW  temperature-depth profiles over one rotation
    temperature_statistics.pdf     0.49 TW  mean / peak / minimum / range, both bodies
    thermal_force_torque.pdf       1.00 TW  body-fixed force and torque, product window
    relative_acceleration_rtn.pdf  1.00 TW  Dimorphos-minus-Didymos thermal acceleration, RTN
    infrared_on_spacecraft.pdf     1.00 TW  infrared irradiance along the reference spacecraft trajectory
    shape_<body>.pdf               0.49 TW  shape models coloured by radius
    temperature_map_<...>.pdf      0.49 TW  surface temperature at peak insolation / in eclipse
"""

import argparse
import json
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib as mpl  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
import figstyle as FIG  # noqa: E402  (applies the style on import)

TW = FIG.AIAA_TW
BODIES = ("primary", "secondary")

# Fixed colour assignments of this project (never change them between figures)
BODY_COLOR = {"primary": FIG.BLUE, "secondary": FIG.VERMILLION}
COMP_COLOR = (FIG.VIOLET, FIG.GREEN, FIG.OLIVE)  # x / R,  y / T,  z / N
MAG_COLOR = FIG.DARK  # vector magnitude, global means
FACE_COLOR = (FIG.VIOLET, FIG.GREEN, FIG.ORANGE, FIG.PURPLE, FIG.SKY, FIG.OLIVE)
PHASE_COLOR = (FIG.VIOLET, FIG.GREEN, FIG.ORANGE, FIG.PURPLE)
TEMP_CMAP = FIG.CMAP_SEQ


# ============================================================
# Run data
# ============================================================
def load_obj(path, scale=1000.0):
    """Vertices [m] and 0-based faces of an OBJ in km (the TPM loads it with scale=1000)."""
    V, F = [], []
    with open(path) as f:
        for line in f:
            if line.startswith("v "):
                V.append([float(x) for x in line.split()[1:4]])
            elif line.startswith("f "):
                F.append([int(tok.split("/")[0]) - 1 for tok in line.split()[1:4]])
    return scale * np.asarray(V), np.asarray(F, int)


class Run:
    """Everything one figure set needs, read from a run directory."""

    def __init__(self, run_dir):
        self.dir = os.path.abspath(run_dir)
        with open(os.path.join(self.dir, "run_summary.json")) as f:
            self.S = json.load(f)
        S, cfg = self.S, self.S["config"]
        self.cfg = cfg
        self.P = dict(S["rotation_period_s"])
        self.dt = S["time_step_s"]
        self.name = {b: cfg[b]["spice_name"].title() for b in BODIES}
        rd = lambda b, f: pd.read_csv(os.path.join(self.dir, b, f))  # noqa: E731
        self.diag = {b: rd(b, "diagnostics.csv") for b in BODIES}
        self.ft = {b: rd(b, "thermal_force_torque.csv") for b in BODIES}
        self.Ts = {b: rd(b, "surface_temperature.csv") for b in BODIES}
        self.Tz = {b: rd(b, "subsurface_temperature.csv") for b in BODIES}
        p = os.path.join(self.dir, "system", "relative_acceleration_rtn.csv")
        self.sys = pd.read_csv(p) if os.path.exists(p) else None
        self.t = self.diag["primary"]["time"].to_numpy()
        self.i0 = S["product_window"]["i_start"] - 1  # 0-based first product sample
        self.i1 = S["product_window"]["i_end"] - 1
        self.iT = S["temperature_window"]["i_start"] - 1
        self.ratio = {b: np.asarray(S["cycle_energy_ratio"][b]) for b in BODIES}
        self.budget = S.get("cycle_energy_budget")  # ratio / storage / closure per rotation
        self.ftrans = S.get("force_transient")  # second difference of the rotation-mean force
        self.n_reset = int(S.get("deep_reset_rotations_applied", 0))
        conv = S.get("convergence", {})
        self.tol_force = conv.get("tolerances", {}).get("force_transient", 1e-3)
        self.faces = {b: list(S["subsurface_faces"][b]) for b in BODIES}
        self.mesh = {}
        for b in BODIES:
            V, F = load_obj(os.path.join(ROOT, cfg[b]["shape"]))
            tri = V[F]
            c = tri.mean(1)
            n = np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0])
            area = 0.5 * np.linalg.norm(n, axis=1)
            r = np.linalg.norm(c, axis=1)
            lat = np.degrees(np.arcsin(c[:, 2] / r))
            lon = np.degrees(np.arctan2(c[:, 1], c[:, 0])) % 360.0
            self.mesh[b] = dict(V=V, F=F, area=area, r=r, lat=lat, lon=lon)
            nT = self.Ts[b].shape[1] - 1
            if nT != len(F):
                raise ValueError(f"{cfg[b]['shape']}: {len(F)} faces, but the run stored {nT}")

    def T_surface(self, b):
        """(n_time, n_face) surface temperature [K] and its times [s] (last secondary rotation)."""
        df = self.Ts[b]
        return df["time"].to_numpy(), df.drop(columns="time").to_numpy()


# ============================================================
# Helpers
# ============================================================
def savefig(fig, path, width=None):
    """Crop to the printed width (default: canvas width) and write a PDF (OneDrive-safe)."""
    FIG.fit_width(fig, width)
    FIG.save(fig, path, bbox_inches="tight")
    plt.close(fig)
    print(f"  {_rel(path)}")


def _rel(path):
    """Path relative to the repository when inside it (for the progress lines)."""
    path = os.path.abspath(path)
    return os.path.relpath(path, ROOT) if path.startswith(ROOT + os.sep) else path


def sci_tex(v, d=2):
    """v in mathtext scientific notation, e.g. $-1.23\\times10^{-12}$."""
    if v == 0.0 or not np.isfinite(v):
        return f"${v:.{d}f}$"
    e = int(np.floor(np.log10(abs(v))))
    m = v / 10.0**e
    if round(abs(m), d) >= 10.0:
        m, e = m / 10.0, e + 1
    return rf"${m:.{d}f}\times10^{{{e}}}$"


def value_grid(ax):
    ax.grid(True, axis="y")
    ax.set_axisbelow(True)


def sci_y(ax):
    ax.ticklabel_format(axis="y", style="sci", scilimits=(-2, 2), useMathText=True)
    ax.yaxis.get_offset_text().set_fontsize(FIG.FS_SMALL)


def face_label(run, b, f):
    m = run.mesh[b]
    lat, lon = int(round(m["lat"][f - 1])), int(round(m["lon"][f - 1])) % 360
    lat_s = "0°" if lat == 0 else f"{lat:+d}°".replace("-", "\u2212")
    return f"F{f} ({lat_s}, {lon}°E)"


def field_mesh(V, F, values, cmap, norm, view, ambient=0.45, zorder=1):
    """
    Per-face coloured shape model for an orthographic 3-D axes at `view`: front faces only, the
    colour of each face modulated by Lambert shading so the relief reads (FIG.stone_mesh with
    a field instead of stone grey), rasterised.
    """
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection

    tri = np.asarray(V, float)[np.asarray(F, int)]
    nrm = np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0])
    if np.einsum("ij,ij->", tri[:, 0] - tri[:, 0].mean(0), nrm) < 0.0:  # inward winding
        nrm = -nrm
    nrm /= np.maximum(np.linalg.norm(nrm, axis=1), 1e-30)[:, None]
    front = nrm @ FIG.view_dir(*view) > 0.0
    light = FIG.view_dir(view[0] + 30.0, view[1] + 35.0)
    shade = ambient + (1.0 - ambient) * np.clip(nrm[front] @ light, 0.0, None)
    fc = np.asarray(cmap(norm(np.asarray(values)[front])))
    fc[:, :3] *= shade[:, None]
    mesh = Poly3DCollection(tri[front], facecolors=fc, edgecolors=fc, linewidths=0.15,
                            antialiased=False, zorder=zorder)
    mesh.set_rasterized(True)
    return mesh


def set_axes_true_shape(ax, pts, pad=0.04):
    """Box aspect = data extents, so an elongated body is not stretched round."""
    lo, hi = pts.min(0), pts.max(0)
    span = np.maximum(hi - lo, 1e-9)
    lo, hi = lo - pad * span, hi + pad * span
    ax.set_xlim(lo[0], hi[0])
    ax.set_ylim(lo[1], hi[1])
    ax.set_zlim(lo[2], hi[2])
    ax.set_box_aspect(hi - lo)


def view_toward(s, d_azim=-35.0, elev=25.0):
    """(elev, azim) of a camera on the side of the unit vector s (the Sun), turned by d_azim."""
    return (elev, float(np.degrees(np.arctan2(s[1], s[0]))) + d_azim)


def mesh_scene(path, V, F, values, cmap, norm, cbar_label, view=FIG.VIEW, width=None):
    """One shape model coloured by a per-face field, with a colour bar beside the drawn box."""
    width = 0.49 * TW if width is None else width
    fig = plt.figure(figsize=(1.6 * width, 1.2 * width))
    ax = FIG.new_3d(fig, view=view)
    ax.add_collection3d(field_mesh(V, F, values, cmap, norm, view))
    set_axes_true_shape(ax, V)
    FIG.style_3d(ax, labels=("$x$  [m]", "$y$  [m]", "$z$  [m]"), nticks=4)
    cax = fig.add_axes([0, 0, 0.02, 0.3])
    cb = fig.colorbar(mpl.cm.ScalarMappable(norm, cmap), cax=cax)
    cb.set_label(cbar_label, fontsize=FIG.FS_NOTE)
    cb.ax.tick_params(labelsize=FIG.FS_SMALL)
    cb.outline.set_linewidth(0.4)

    def attach(bb):  # colour bar to the right of the drawn box, 70 % of its height
        W, H = fig.get_size_inches()
        cax.set_position([(bb.x1 + 0.10) / W, (bb.y0 + 0.15 * bb.height) / H,
                          0.07 / W, 0.7 * bb.height / H])

    crop = FIG.fit_3d(fig, ax, width, attach, decorations=[cax])
    FIG.save(fig, path, bbox_inches=crop)
    plt.close(fig)
    print(f"  {_rel(path)}")


# ============================================================
# Figures
# ============================================================
def fig_energy_balance(run, out):
    """
    Absorbed and emitted power (top); per-rotation energy budget, E_emit/E_abs - 1 against the
    heat released by the subsurface -dU/E_abs, which it equals when the budget closes (middle);
    spin-up transient of the rotation-mean force, the convergence criterion (bottom).
    """
    has_fc = run.ftrans is not None
    nrow = 3 if has_fc else 2
    fig, axs = plt.subplots(nrow, 1, figsize=(TW, 1.05 + 1.25 * nrow), sharex=True, layout="constrained",
                            height_ratios=(1.3,) + (1.0,) * (nrow - 1))
    fig.get_layout_engine().set(w_pad=0.02, h_pad=0.03, hspace=0.04)
    ax1, ax2 = axs[0], axs[1]
    th = (run.t - run.t[0]) / 3600.0
    k = int(round(run.P["secondary"] / run.dt))
    n_cyc = len(run.ratio["primary"])
    tc = th[(np.arange(n_cyc) * k + k // 2)]
    for ax in axs:
        for c in range(1, n_cyc, 2):
            ax.axvspan(th[c * k], th[min((c + 1) * k, len(th) - 1)], color=FIG.SPAN, lw=0, zorder=0)
        ax.axvline(th[run.i0], color="0.55", lw=0.6, ls=":", zorder=1)
        for c in range(1, run.n_reset + 1):  # deep-layer resets at the end of these rotations
            ax.axvline(th[c * k], color=FIG.WINE, lw=0.6, ls="--", zorder=1)
    nm = run.name
    cols = []  # legend columns (one per group), filled column by column
    for b in BODIES:
        d, c = run.diag[b], BODY_COLOR[b]
        ax1.plot(th, d["absorbed_power"], color=c, lw=0.9, zorder=3)
        ax1.plot(th, d["emitted_power"], color=FIG.shade(c, 0.35), lw=0.9, ls="--", zorder=4)
        cols.append([(Line2D([], [], color=c, lw=0.9), f"{nm[b]} Absorbed"),
                     (Line2D([], [], color=FIG.shade(c, 0.35), lw=0.9, ls="--"), f"{nm[b]} Emitted")])
    ax1.set_yscale("log")
    ax1.set_ylabel("Power  [W]")
    value_grid(ax1)

    ax2.axhline(0.0, color="0.35", lw=0.6, zorder=2)
    for b in BODIES:
        c = BODY_COLOR[b]
        ax2.plot(tc, run.ratio[b] - 1.0, "-o", lw=0.9, ms=4.0, zorder=5, **FIG.marker(c))
        if run.budget is not None:  # not across a reset, where heat is moved by hand
            q = slice(run.n_reset, None)
            ax2.plot(tc[q], -np.asarray(run.budget[b]["storage"])[q], ls="none", marker="o", ms=6.0,
                     mfc="none", mec=c, mew=0.9, zorder=4)
    ax2.set_ylabel("Fraction of Absorbed\nEnergy per Rotation  [-]")
    value_grid(ax2)
    col = [(Line2D([], [], ls="-", marker="o", ms=4.0, lw=0.9, **FIG.marker(FIG.GREY)),
            r"$E_\mathrm{emit}/E_\mathrm{abs} - 1$")]
    if run.budget is not None:
        col.append((Line2D([], [], ls="none", marker="o", ms=6.0, mfc="none", mec=FIG.GREY, mew=0.9),
                    r"Heat Released by Subsurface $-\Delta U/E_\mathrm{abs}$"))
    cols.append(col)

    if has_fc:
        ax3 = axs[2]
        ax3.axhline(run.tol_force, color="0.35", lw=0.6, ls="--", zorder=2)
        for b in BODIES:
            v = np.asarray(run.ftrans[b], float)
            ax3.plot(tc[2:2 + v.size], v, "-s", lw=0.9, ms=3.6, zorder=5, **FIG.marker(BODY_COLOR[b]))
        ax3.set_yscale("log")
        ax3.set_ylabel("Force Transient  [-]")
        value_grid(ax3)
        e = int(round(np.log10(run.tol_force)))
        cols.append([(Line2D([], [], ls="-", marker="s", ms=3.6, lw=0.9, **FIG.marker(FIG.GREY)),
                      r"Force Transient $|\bar F_c - 2\bar F_{c-1} + \bar F_{c-2}|\,/\,|\bar F_c|$"),
                     (Line2D([], [], color="0.35", lw=0.6, ls="--"), rf"Tolerance $10^{{{e}}}$")])
    axs[-1].set_xlabel("Time Since Run Start  [h]")
    axs[-1].set_xlim(th[0], th[-1])
    cols[-1].append((Line2D([], [], color="0.55", lw=0.6, ls=":"), "Product Window Start"))
    if run.n_reset:
        cols[-1].append((Line2D([], [], color=FIG.WINE, lw=0.6, ls="--"), "Deep-Layer Reset"))
    nr = max(len(c) for c in cols)
    blank = (Line2D([], [], lw=0, alpha=0.0), "")
    items = [it for c in cols for it in c + [blank] * (nr - len(c))]
    fig.legend([i[0] for i in items], [i[1] for i in items], loc="outside upper center", ncol=len(cols),
               fontsize=FIG.FS_NOTE, frameon=False)
    savefig(fig, os.path.join(out, "energy_balance.pdf"))


def fig_surface_temperature(run, out):
    """Surface temperature of the stored faces over the last secondary rotation, both bodies."""
    fig, axs = plt.subplots(1, 2, figsize=(TW, 2.55), sharey=True, layout="constrained")
    fig.get_layout_engine().set(w_pad=0.02, h_pad=0.03, wspace=0.04)
    for ax, b in zip(axs, BODIES):
        t, T = run.T_surface(b)
        th = (t - t[0]) / 3600.0
        w = run.mesh[b]["area"] / run.mesh[b]["area"].sum()
        ax.fill_between(th, T.min(1), T.max(1), color="0.88", lw=0, zorder=1)
        for j, f in enumerate(run.faces[b]):
            ax.plot(th, T[:, f - 1], color=FACE_COLOR[j % len(FACE_COLOR)], lw=0.9, zorder=3,
                    label=face_label(run, b, f))
        ax.plot(th, T @ w, color=MAG_COLOR, lw=1.0, ls="--", zorder=4, label="Area-Weighted Mean")
        ax.fill_between([], [], [], color="0.88", lw=0, label="All-Face Range")
        ax.set_xlim(th[0], th[-1])
        ax.set_xlabel("Time in Last Rotation of Dimorphos  [h]")
        ax.set_ylabel(f"{run.name[b]} Surface Temperature  [K]")
        ax.yaxis.set_tick_params(labelleft=True)
        value_grid(ax)
        FIG.legend_above(ax, ncol=3, fontsize=FIG.FS_SMALL, handlelength=1.4, columnspacing=0.8)
    savefig(fig, os.path.join(out, "surface_temperature.pdf"))


def fig_subsurface(run, out):
    """
    Temperature against depth on the first stored face of each body, at four phases of the
    body's own rotation (the last full rotation inside the stored window), over the grey
    daily range.
    """
    fig, axs = plt.subplots(1, 2, figsize=(TW, 2.55), layout="constrained")
    fig.get_layout_engine().set(w_pad=0.02, h_pad=0.03, wspace=0.06)
    for ax, b in zip(axs, BODIES):
        df = run.Tz[b]
        f = run.faces[b][0]
        times = np.unique(df["time"].to_numpy())
        depth = np.unique(df["depth"].to_numpy())
        Tz = df[f"face_{f}"].to_numpy().reshape(len(times), len(depth))
        P = run.P[b]
        t_ph0 = times[-1] - P  # the last full rotation of this body inside the window
        lo, hi = Tz[times >= t_ph0 - 1.0].min(0), Tz[times >= t_ph0 - 1.0].max(0)
        amp = hi - lo
        deep = np.nonzero(amp < 0.01 * amp[0])[0]
        zmax = min(depth[-1], 1.3 * depth[deep[0]]) if deep.size else depth[-1]
        dz = 100.0 * depth
        ax.fill_betweenx(dz, lo, hi, color="0.88", lw=0, zorder=1)
        for j, q in enumerate((0.0, 0.25, 0.5, 0.75)):
            i = int(np.argmin(np.abs(times - (t_ph0 + q * P))))
            ax.plot(Tz[i], dz, color=PHASE_COLOR[j], lw=0.9, zorder=3)
        ax.set_ylim(100.0 * zmax, 0.0)
        ax.set_xlabel(f"{run.name[b]} Temperature, {face_label(run, b, f)}  [K]")
        ax.set_ylabel("Depth  [cm]")
        ax.grid(True, axis="x")
        ax.set_axisbelow(True)
    h = [Line2D([], [], color=c, lw=0.9) for c in PHASE_COLOR] + [Patch(fc="0.88", ec="none")]
    lab = [r"$t = 0$", r"$t = P/4$", r"$t = P/2$", r"$t = 3P/4$", "Range over One Rotation"]
    fig.legend(h, lab, loc="outside upper center", ncol=5, fontsize=FIG.FS_NOTE, frameon=False,
               title="Phase of Each Body's Own Rotation Period $P$", title_fontsize=FIG.FS_NOTE)
    savefig(fig, os.path.join(out, "subsurface_temperature.pdf"))


def temperature_stats(run, b):
    _, T = run.T_surface(b)
    w = run.mesh[b]["area"] / run.mesh[b]["area"].sum()
    return {"Mean": float((T @ w).mean()), "Peak": float(T.max()), "Minimum": float(T.min()),
            "Range": float(T.max() - T.min())}


def fig_temperature_statistics(run, out):
    """Area-weighted mean, peak, minimum and range of the surface temperature, last rotation."""
    fig, ax = plt.subplots(figsize=(0.49 * TW, 2.15))
    st = {b: temperature_stats(run, b) for b in BODIES}
    names = list(st["primary"])
    x = np.arange(len(names)) * 1.25
    w = 0.5
    for b, off in zip(BODIES, (-0.5 * w, 0.5 * w)):
        ax.bar(x + off, [st[b][k] for k in names], w, color=BODY_COLOR[b], edgecolor="w", lw=0.3,
               label=run.name[b], zorder=2)
    ax.set_xticks(x)
    ax.set_xticklabels(names)
    ax.tick_params(axis="x", labelsize=FIG.FS_NOTE, length=0)
    ax.set_xlim(x[0] - 0.7, x[-1] + 0.7)
    ax.set_ylabel("Surface Temperature  [K]")
    value_grid(ax)
    FIG.legend_above(ax, ncol=2, fontsize=FIG.FS_NOTE, handlelength=1.2)
    savefig(fig, os.path.join(out, "temperature_statistics.pdf"))
    return st


def fig_force_torque(run, out):
    """
    Body-fixed thermal force and torque of both bodies over the product window; the torque about
    the volume centroid (centre of mass for a uniform density) when the run has it, else about
    the body-fixed origin.
    """
    fig, axs = plt.subplots(2, 2, figsize=(TW, 0.45 + 1.45 * 2), sharex=True, layout="constrained")
    fig.get_layout_engine().set(w_pad=0.02, h_pad=0.03, hspace=0.04, wspace=0.06)
    sl = slice(run.i0, run.i1 + 1)
    for j, b in enumerate(BODIES):
        d = run.ft[b].iloc[sl]
        th = (d["time"].to_numpy() - d["time"].iloc[0]) / 3600.0
        tq = "torque_centroid" if "torque_centroid_x" in d else "torque"
        for i, (q, unit) in enumerate((("force", "N"), (tq, "N m"))):
            ax = axs[i, j]
            V = d[[f"{q}_x", f"{q}_y", f"{q}_z"]].to_numpy()
            for k in range(3):
                ax.plot(th, V[:, k], color=COMP_COLOR[k], lw=0.8, zorder=3)
            ax.plot(th, np.linalg.norm(V, axis=1), color=MAG_COLOR, lw=0.9, ls="--", zorder=4)
            ax.axhline(0.0, color="0.35", lw=0.6, zorder=1)
            ax.set_ylabel(f"{run.name[b]} {'Force' if i == 0 else 'Torque'}  [{unit}]")
            ax.set_xlim(th[0], th[-1])
            sci_y(ax)
            value_grid(ax)
    for ax in axs[-1]:
        ax.set_xlabel("Time Since Product Window Start  [h]")
    h = [Line2D([], [], color=c, lw=0.8) for c in COMP_COLOR]
    h.append(Line2D([], [], color=MAG_COLOR, lw=0.9, ls="--"))
    about = ("Torque about the Volume Centroid" if "torque_centroid_x" in run.ft["primary"]
             else "Torque about the Body-Fixed Origin")
    fig.legend(h, [r"$x$", r"$y$", r"$z$", "Magnitude"], loc="outside upper center", ncol=4,
               fontsize=FIG.FS_NOTE, frameon=False, title=f"Body-Fixed Components; {about}",
               title_fontsize=FIG.FS_NOTE)
    savefig(fig, os.path.join(out, "thermal_force_torque.pdf"))


def fig_relative_acceleration(run, out):
    """Thermal acceleration of Dimorphos relative to Didymos in the mutual-orbit RTN frame."""
    if run.sys is None:
        print("  (no system/relative_acceleration_rtn.csv: skipped the RTN figure)")
        return None
    S = run.S["relative_acceleration_rtn"]
    d = run.sys.iloc[run.i0:run.i1 + 1]
    th = (d["time"].to_numpy() - d["time"].iloc[0]) / 3600.0
    fig, ax = plt.subplots(figsize=(TW, 2.3))
    ax.axhline(0.0, color="0.35", lw=0.6, zorder=1)
    h, lab = [], []
    for k, (col, key) in enumerate((("a_R", "mean_R"), ("a_T", "mean_T"), ("a_N", "mean_N"))):
        c = COMP_COLOR[k]
        ax.plot(th, d[col], color=c, lw=0.8, zorder=3)
        ax.axhline(S[key], color=FIG.shade(c, 0.35), lw=1.0, ls="--", zorder=4)
        h.append((Line2D([], [], color=c, lw=0.8), Line2D([], [], color=FIG.shade(c, 0.35), lw=1.0, ls="--")))
        lab.append(rf"$a_{col[-1]}$, Mean {sci_tex(S[key])} m s$^{{-2}}$")
    dadt = S["byorp_da_dt_m_per_yr"]
    lab[1] += rf", $\dot a = 2\langle a_T\rangle/n = {100 * dadt:+.2f}$ cm yr$^{{-1}}$"
    ax.set_xlim(th[0], th[-1])
    ax.set_xlabel("Time Since Product Window Start  [h]")
    ax.set_ylabel(f"{run.name['secondary']} $-$ {run.name['primary']}\nThermal Acceleration  [m s$^{{-2}}$]")
    sci_y(ax)
    value_grid(ax)
    FIG.legend_above(ax, h, lab, ncol=1, y=1.05, fontsize=FIG.FS_NOTE, handlelength=2.6,
                     title="Series and Mean over the Last Rotation of Dimorphos",
                     title_fontsize=FIG.FS_NOTE)
    savefig(fig, os.path.join(out, "relative_acceleration_rtn.pdf"))
    return S


def fig_infrared(run, out):
    """
    Thermal-infrared irradiance of both bodies along the run's reference spacecraft trajectory
    (scb_infrared.json, as the TPM pipeline evaluated it), and the spacecraft's distance to them.
    """
    p = os.path.join(run.dir, "scb_infrared.json")
    S = run.S.get("infrared_on_spacecraft", {})
    if not os.path.exists(p) or "spacecraft" not in S:
        print("  (no reference trajectory in scb_infrared.json: skipped the infrared figure)")
        return None
    with open(p) as f:
        doc = json.load(f)
    ref = doc["reference_trajectory"]
    t = np.asarray(doc["epochs"]["values"])
    th = (t - t[0]) / 3600.0
    P = np.asarray(ref["position"]["values"])
    E = {b: np.asarray(ref["irradiance"]["values"][run.cfg[b]["spice_name"]]) for b in BODIES}
    centre = {b: np.asarray(doc["bodies"][run.cfg[b]["spice_name"]]["center"]["values"]) for b in BODIES}
    total = np.linalg.norm(E["primary"] + E["secondary"], axis=1)
    ratio = total / np.asarray(ref["solar_irradiance"]["values"])

    fig, axs = plt.subplots(2, 1, figsize=(TW, 0.45 + 1.45 * 2), sharex=True, layout="constrained")
    fig.get_layout_engine().set(h_pad=0.03, hspace=0.04)
    ax = axs[0]
    for b in BODIES:
        ax.plot(th, np.linalg.norm(E[b], axis=1), color=BODY_COLOR[b], lw=0.9, zorder=3)
    ax.plot(th, total, color=MAG_COLOR, lw=0.9, ls="--", zorder=4)
    ax.set_yscale("log")
    ax.set_ylabel("Infrared Irradiance  [W m$^{-2}$]")
    value_grid(ax)
    ax = axs[1]
    for b in BODIES:
        ax.plot(th, np.linalg.norm(P - centre[b], axis=1) / 1e3, color=BODY_COLOR[b], lw=0.9, zorder=3)
    ax.set_ylabel(f"Distance of {ref['spacecraft'].title()}  [km]")
    ax.set_xlabel("Time Since Product Window Start  [h]")
    ax.set_xlim(th[0], th[-1])
    value_grid(ax)
    h = [Line2D([], [], color=BODY_COLOR[b], lw=0.9) for b in BODIES]
    h.append(Line2D([], [], color=MAG_COLOR, lw=0.9, ls="--"))
    q = S["ratio_to_solar_irradiance"]
    title = (f"Reference Trajectory of {ref['spacecraft'].title()}; Total / Solar Irradiance "
             f"{sci_tex(q['min'], 1)} to {sci_tex(q['max'], 1)}")
    fig.legend(h, [run.name[b] for b in BODIES] + ["Total"], loc="outside upper center", ncol=3,
               fontsize=FIG.FS_NOTE, frameon=False, title=title, title_fontsize=FIG.FS_NOTE)
    savefig(fig, os.path.join(out, "infrared_on_spacecraft.pdf"))
    return dict(spacecraft=ref["spacecraft"], ratio_to_solar_min=float(ratio.min()),
                ratio_to_solar_max=float(ratio.max()), irradiance_total_max_W_m2=float(total.max()))


def fig_shapes(run, out):
    cmap = plt.get_cmap(TEMP_CMAP)
    for b in BODIES:
        m = run.mesh[b]
        norm = mpl.colors.Normalize(m["r"].min(), m["r"].max())
        mesh_scene(os.path.join(out, f"shape_{run.name[b].lower()}.pdf"), m["V"], m["F"], m["r"],
                   cmap, norm, "Facet-Centre Radius  [m]")


def fig_temperature_maps(run, out):
    """
    Surface temperature at the instant of highest mean temperature of each body, and on
    Dimorphos at its lowest absorbed power (the eclipse by Didymos, if the geometry has one).
    One colour scale for all maps. The camera looks from the Sun's side of each body.
    """
    sun = None
    if run.sys is not None:
        sun = {"primary": run.sys[["sun_dir_x", "sun_dir_y", "sun_dir_z"]].to_numpy()}
        if "sun_dir_sec_x" in run.sys:
            sun["secondary"] = run.sys[["sun_dir_sec_x", "sun_dir_sec_y", "sun_dir_sec_z"]].to_numpy()
    cases = []
    for b in BODIES:
        _, T = run.T_surface(b)
        w = run.mesh[b]["area"] / run.mesh[b]["area"].sum()
        cases.append((b, "peak", int(np.argmax(T @ w))))
    P_abs = run.diag["secondary"]["absorbed_power"].to_numpy()[run.iT:]
    i_ecl = int(np.argmin(P_abs))
    ecl_frac = P_abs[i_ecl] / np.median(P_abs)
    cases.append(("secondary", "eclipse" if ecl_frac < 0.5 else "min_insolation", i_ecl))
    lo = min(run.T_surface(b)[1][i].min() for b, _, i in cases)
    hi = max(run.T_surface(b)[1][i].max() for b, _, i in cases)
    norm = mpl.colors.Normalize(lo, hi)
    cmap = plt.get_cmap(TEMP_CMAP)
    info = []
    for b, tag, i in cases:
        m = run.mesh[b]
        T = run.T_surface(b)[1][i]
        view = FIG.VIEW
        if sun is not None and b in sun:
            view = view_toward(sun[b][run.iT + i])
        name = f"temperature_map_{run.name[b].lower()}_{tag}.pdf"
        mesh_scene(os.path.join(out, name), m["V"], m["F"], T, cmap, norm, "Surface Temperature  [K]",
                   view=view)
        info.append(dict(file=name, sample=i, hours_into_window=i * run.dt / 3600.0,
                         T_min=float(T.min()), T_max=float(T.max())))
    info[-1]["absorbed_power_over_median"] = float(ecl_frac)
    return info


# ============================================================
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("run_dir", help="run directory written by scripts/run_tpm.jl (output/<name>)")
    ap.add_argument("--out", help="figure directory (default figures/<run name>)")
    a = ap.parse_args(argv)
    run = Run(a.run_dir)
    out = a.out or os.path.join(ROOT, "figures", os.path.basename(run.dir.rstrip("/")))
    os.makedirs(out, exist_ok=True)
    print(f"{run.dir} -> {out}")
    fig_energy_balance(run, out)
    fig_surface_temperature(run, out)
    fig_subsurface(run, out)
    st = fig_temperature_statistics(run, out)
    fig_force_torque(run, out)
    rtn = fig_relative_acceleration(run, out)
    ir = fig_infrared(run, out)
    fig_shapes(run, out)
    maps = fig_temperature_maps(run, out)
    report = dict(temperature_statistics_K=st, temperature_maps=maps,
                  cycle_energy_ratio={b: run.ratio[b].tolist() for b in BODIES},
                  convergence=run.S.get("convergence"), relative_acceleration_rtn=rtn,
                  infrared_on_spacecraft=ir)
    FIG._write_bytes(os.path.join(out, "figure_numbers.json"), json.dumps(report, indent=1).encode())


if __name__ == "__main__":
    main()
