"""How much of the TPM thermal recoil a Sun-angle temperature table keeps.

Scarabaeus's `ThermalRadiation` (spacecraft thermal re-radiation) gives each surface a
temperature read from a table T(theta, d), with cos(theta) = rho . u_sun, and sums
a_i = -(2/3) sigma eps A_i T_i^4 n_i / (m c). This script applies that form to the asteroid
facets of a finished run and compares it with the TPM force, over the last secondary rotation
(the window `surface_temperature.csv` holds):

  A  TPM force (emission, scattered sunlight and re-absorbed photons; ATPM v0.3.1)
  B  the Lambertian emission sum with the TPM temperatures: the formula alone
  C  one table per facet, rho = facet normal: the best single-valued T(theta)
  D  one table per facet, rho = the normal turned about the body z axis by a per-facet lag
     (-90..90 deg), with separate lit and shadow tables

C and D are in-sample means in 5-degree bins over the same samples: the most a table can hold
for this one day, not a forecast for another epoch.

Usage: python3 tools/table_model_check.py output/hera_ops
"""
import json
import sys

import numpy as np

SIGMA = 5.670374419e-8   # W m^-2 K^-4
C_LIGHT = 299792458.0    # m/s
N_BINS = 36              # 5-degree bins in [0, 180] deg
LAGS = np.deg2rad(np.arange(-90, 91, 5))
SUN_COLUMNS = {"primary": slice(7, 10), "secondary": slice(10, 13)}


def load_obj(path, scale=1000.0):
    """Unit normals, areas [m^2] and centres [m] of the facets of an OBJ in km."""
    v, f = [], []
    with open(path) as io:
        for line in io:
            if line.startswith("v "):
                v.append([float(x) for x in line.split()[1:4]])
            elif line.startswith("f "):
                f.append([int(x.split("/")[0]) - 1 for x in line.split()[1:4]])
    v, f = np.array(v) * scale, np.array(f)
    a, b, c = v[f[:, 0]], v[f[:, 1]], v[f[:, 2]]
    cr = np.cross(b - a, c - a)
    norm = np.linalg.norm(cr, axis=1)
    return cr / norm[:, None], 0.5 * norm, (a + b + c) / 3.0


def read_csv(path):
    return np.loadtxt(path, delimiter=",", skiprows=1)


def emission_force_torque(T, normals, areas, centres, about, emissivity):
    """Lambertian recoil sum (ThermalRadiation's formula): force [N] and torque [N m] per sample."""
    w = -(2.0 / 3.0) * emissivity * SIGMA * areas * T**4 / C_LIGHT
    return w @ normals, w @ np.cross(centres - about, normals)


def binned_table(T, theta, lit=None):
    """Per-facet in-sample mean of T in theta bins (and lit/shadow): fitted T and rms per facet."""
    n_t, n_f = T.shape
    k = np.minimum((theta / np.pi * N_BINS).astype(int), N_BINS - 1)
    n_b = N_BINS
    if lit is not None:
        k, n_b = k + N_BINS * lit, 2 * N_BINS
    key = (np.arange(n_f)[None, :] * n_b + k).ravel()
    total = np.bincount(key, weights=T.ravel(), minlength=n_f * n_b)
    count = np.bincount(key, minlength=n_f * n_b)
    fit = (total / np.maximum(count, 1))[key].reshape(n_t, n_f)
    return fit, np.sqrt(np.mean((fit - T) ** 2, axis=0))


def turn_about_z(v, phi):
    c, s = np.cos(phi), np.sin(phi)
    return np.stack([c * v[:, 0] - s * v[:, 1], s * v[:, 0] + c * v[:, 1], v[:, 2]], axis=1)


def check_body(run, summary, rtn, body):
    cfg = summary["config"][body]
    normals, areas, centres = load_obj(cfg["shape"])
    about = np.array(summary["shapes"][body]["volume_centroid_m"])
    eps = cfg["thermal"]["emissivity"]

    k = int(round(summary["rotation_period_s"]["secondary"] / summary["time_step_s"]))
    temps = read_csv(f"{run}/{body}/surface_temperature.csv")[-k:]
    t, T = temps[:, 0], temps[:, 1:]
    ft = read_csv(f"{run}/{body}/thermal_force_torque.csv")
    i_rtn, i_ft = np.searchsorted(rtn[:, 0], t), np.searchsorted(ft[:, 0], t)
    if not (np.array_equal(rtn[i_rtn, 0], t) and np.array_equal(ft[i_ft, 0], t)):
        raise ValueError(f"{body}: the temperature epochs are not on the output grid")
    u = rtn[i_rtn][:, SUN_COLUMNS[body]]
    u /= np.linalg.norm(u, axis=1)[:, None]

    models = {"A": (ft[i_ft][:, 1:4], ft[i_ft][:, 13:16])}
    models["B"] = emission_force_torque(T, normals, areas, centres, about, eps)

    cos_n = np.clip(u @ normals.T, -1.0, 1.0)
    T_c, rms_c = binned_table(T, np.arccos(cos_n))
    models["C"] = emission_force_torque(T_c, normals, areas, centres, about, eps)

    lit = (cos_n > 0).astype(int)
    rms_d = np.full(normals.shape[0], np.inf)
    T_d = np.zeros_like(T)
    for phi in LAGS:
        fit, rms = binned_table(T, np.arccos(np.clip(u @ turn_about_z(normals, phi).T, -1, 1)), lit)
        better = rms < rms_d
        rms_d[better], T_d[:, better] = rms[better], fit[:, better]
    models["D"] = emission_force_torque(T_d, normals, areas, centres, about, eps)

    F_a = models["A"][0]
    scale = np.mean(np.linalg.norm(F_a, axis=1))
    rows = {}
    for name, (F, tq) in models.items():
        rows[name] = {"mean_force_body_N": F.mean(0).tolist(),
                      "mean_torque_z_centroid_Nm": float(tq[:, 2].mean()),
                      "rms_force_error_rel": float(np.sqrt(np.mean(np.sum((F - F_a) ** 2, 1))) / scale)}
    return {"n_samples": int(len(t)), "temperature_rms_K": {"C": float(rms_c.mean()), "D": float(rms_d.mean())},
            "models": rows}


def main(run):
    with open(f"{run}/run_summary.json") as io:
        summary = json.load(io)
    rtn = read_csv(f"{run}/system/relative_acceleration_rtn.csv")
    m2 = summary["mass_kg"]["secondary"]
    result = {b: check_body(run, summary, rtn, b) for b in ("primary", "secondary")}
    for body, r in result.items():
        print(f"{body}: {r['n_samples']} samples; table temperature rms "
              f"C {r['temperature_rms_K']['C']:.1f} K, D {r['temperature_rms_K']['D']:.1f} K")
        ref = r["models"]["A"]
        for name, row in r["models"].items():
            tz = row["mean_torque_z_centroid_Nm"]
            line = (f"  {name}  <tau_z> {tz:+.3e} N m ({tz / ref['mean_torque_z_centroid_Nm'] - 1:+.0%})"
                    f"  per-step |dF|/|F| {row['rms_force_error_rel']:.2f}")
            if body == "secondary":
                # DIMORPHOS_FIXED: +X to Didymos, +Y along Didymos' velocity, so -Y is along-track
                aT = -row["mean_force_body_N"][1] / m2
                line += f"  own <a_T> {aT:+.3e} m/s^2 ({aT / (-ref['mean_force_body_N'][1] / m2) - 1:+.0%})"
            print(line)
    return result


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "output/hera_ops")
