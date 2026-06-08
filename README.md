# Thermophysical Modeling of (65803) Didymos–Dimorphos

A Julia/Jupyter workflow that runs a **binary thermophysical model (TPM)** of the
Didymos–Dimorphos asteroid system — the target of NASA's **DART** and ESA's **Hera**
missions — and exports the resulting thermal **forces and torques** (the Yarkovsky and
YORP drivers) for use in an external orbit/attitude propagator.

The model solves the 1-D heat-conduction equation on every facet of both shape models,
including self-shadowing, self-heating, and mutual (binary) shadowing/eclipses, then
integrates the anisotropic thermal photon recoil into a net force and torque on each body.

---

## Contents

| Path | Description |
|------|-------------|
| `TPM_Didymos_enhanced.ipynb` | Main notebook: download data → build ephemerides → run TPM → analyze → export. |
| `kernel/` | SPICE kernels (auto-downloaded on first run). |
| `shape/` | Polyhedral shape models in OBJ format (auto-downloaded on first run). |
| `output/` | Generated results — CSV bundles and `propagation_inputs.json`. |

---

## Requirements

- **Julia ≥ 1.11**
- A Jupyter environment with the [IJulia](https://github.com/JuliaLang/IJulia.jl) kernel
  (or run the notebook in VS Code).

### Julia packages

Installed automatically by the first cell of the notebook:

- [`AsteroidThermoPhysicalModels.jl`](https://github.com/Astroshaper/AsteroidThermoPhysicalModels.jl)
  — the TPM solver
- [`AsteroidShapeModels.jl`](https://github.com/Astroshaper/AsteroidShapeModels.jl)
  — shape-model loading, face visibility, BVH ray tracing
- [`SPICE.jl`](https://github.com/JuliaAstro/SPICE.jl) — ephemerides and reference frames
- `StaticArrays`, `Rotations` — geometry
- `CairoMakie`, `GeometryBasics` — plotting (tested with CairoMakie 0.15 / Makie 0.24)
- `JSON` — propagation-input export
- `Downloads`, `Statistics`, `LinearAlgebra`, `Dates` — standard library

> **Note on versions.** The notebook is matched to the package versions currently resolved
> in the environment (`AsteroidThermoPhysicalModels` on `main`, ~v0.2.0-dev). The solver
> reads the ephemeris fields `time`, `sun`, `sec`, `P2S`; older tagged releases used a
> different naming (`sun1`/`sun2`). If you pin a different version, check the `run_TPM!`
> signature and adjust the `ephem` named tuple accordingly.

---

## Data sources

All input data are downloaded automatically from ESA's public Hera SPICE archive:

```
https://spiftp.esac.esa.int/data/SPICE/HERA/kernels/
```

This includes the leapseconds kernel, planetary/asteroid ephemerides, the Didymos/Dimorphos
frame and PCK kernels, and the two OBJ shape models. The download helper validates each file
and **rejects HTML error/login pages**, so a broken mirror fails loudly instead of silently
saving junk that would later surface as a cryptic SPICE error.

---

## Running

1. Open `TPM_Didymos_enhanced.ipynb`.
2. Run the cells top to bottom. The first run installs packages and downloads ~10 MB of
   kernels and shape models; subsequent runs reuse the cached files.
3. The TPM integration (the `run_TPM!` cell) is the heavy step.

Key run parameters (in the ephemerides cell) you may want to change:

- `ncycles` — number of secondary rotation periods to integrate (convergence).
- `nsteps_in_cycle` — time steps per rotation (resolution).
- The start epoch, currently `2027-02-18T00:00:00` UTC.
- Thermal properties (`k`, `ρ`, `Cₚ`, reflectances, emissivity) — assignable independently
  for the primary and secondary.

---

## Outputs

### Native CSV export — `output/pri/` and `output/sec/`

| File | Contents |
|------|----------|
| `physical_quantities.csv` | time, `E_in`, `E_out`, force (x,y,z), torque (x,y,z) at every step |
| `surface_temperature.csv` | surface temperature per facet over the saved window |
| `subsurface_temperature.csv` | temperature vs. depth and time for selected facets |
| `thermal_force.csv` | per-facet thermal force vectors |

### Propagation inputs — `output/propagation_inputs.json`

A single self-contained file with the thermal force and torque time series for **both
bodies**, in two frames: **body-fixed** (native TPM output) and **inertial J2000** (rotated
via the SPICE orientation at each epoch). Schema:

```text
metadata : units, frames, epoch, rotation periods, thermal parameters, step counts
time_s   : [n_steps]                         ephemeris time, seconds past J2000 (TDB)
primary / secondary :
    force_bodyfixed_N    : {x:[…], y:[…], z:[…]}   [N]
    torque_bodyfixed_Nm  : {x:[…], y:[…], z:[…]}   [N·m]
    force_inertial_N     : {x:[…], y:[…], z:[…]}   [N]
    torque_inertial_Nm   : {x:[…], y:[…], z:[…]}   [N·m]
    E_in_W, E_out_W      : [n_steps]               [W]
```

Divide a force by the body mass to obtain an acceleration; the torque drives the spin-state
(attitude) integration directly.

### Figures (rendered in the notebook)

- Energy-balance / convergence check (`E_out/E_in` per cycle)
- 3-D shape models and surface-temperature maps at peak insolation and during eclipse
- Diurnal surface-temperature curves and subsurface thermal-wave profiles
- Primary-vs-secondary temperature statistics
- Thermal force and torque time series

---

## References

- Michel, P., et al. (2016). *Science case for the Asteroid Impact Mission (AIM).*
- Naidu, S. P., et al. (2020). *Radar observations and a physical model of binary
  near-Earth asteroid 65803 Didymos.* Icarus.
- ESA Hera SPICE kernel dataset (ESAC SPICE Service).
- Astroshaper: `AsteroidThermoPhysicalModels.jl` and `AsteroidShapeModels.jl`.

---

## License

Released under the MIT License — see [`LICENSE`](LICENSE).

The SPICE kernels and shape models downloaded at runtime are products of ESA / the Hera
project and are subject to their own terms; they are not covered by this repository's license.
