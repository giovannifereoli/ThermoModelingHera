# Thermophysical Modeling of (65803) Didymos–Dimorphos for Hera

A binary **thermophysical model (TPM)** of the Didymos–Dimorphos system, the target of ESA's
**Hera** and NASA's **DART** missions. It runs on the Hera operational SPICE kernels and the
post-DART shape models. It exports the thermal recoil **force and torque** of both bodies (the
Yarkovsky/BYORP and YORP drivers) for orbit and attitude propagation. It also exports their
**thermal-infrared emission**, from which the radiation pressure on a spacecraft near the system
(Hera) follows. Both are force models for **Scarabaeus (SCB)**.

The model solves the 1-D heat-conduction equation on every facet of both shape models, with
self-shadowing, self-heating, mutual shadowing (eclipses) and mutual heating. It then sums the
anisotropic thermal emission into a net force and torque on each body. The solver is
[`AsteroidThermoPhysicalModels.jl`](https://github.com/Astroshaper/AsteroidThermoPhysicalModels.jl),
pinned to v0.3.1.

---

## Layout

| Path | Description |
|------|-------------|
| `src/DidymosTPM.jl` | The pipeline: configuration, downloads, SPICE geometry, the TPM time loop, diagnostics, exports. |
| `scripts/run_tpm.jl` | Headless run of one configuration. |
| `config/hera_ops.toml` | **Hera operations** run (current kernels, post-DART shapes). |
| `config/legacy_2023.toml` | The original notebook's setup, rerun with the fixes (for comparison). |
| `scb/thermal_recoil.py` | Loader of the SCB export and the `scarabaeus.CustomDynamicModel` factory; `scb/test_thermal_recoil.py` tests it. |
| `scb/infrared.py` | Infrared field of the two bodies and its radiation pressure on a spacecraft, as a `scarabaeus.CustomDynamicModel`; `scb/test_infrared.py` tests it. |
| `figures/make_figures.py` | All figures of a run, in the shared journal style (`figstyle.py`). |
| `figstyle.py` | Shared figure style (verbatim copy of the style guide's module). |
| `tools/decimate_shape.py` | Decimates the full SPC shape models (millions of facets) to TPM size. |
| `tools/table_model_check.py` | Compares the TPM force with a Sun-angle temperature table (the form of `scb.ThermalRadiation`); see "Why not `scb.ThermalRadiation`". |
| `TPM_Didymos_enhanced.ipynb` | Notebook driver: run, convergence, forces, figures, SCB usage. |
| `kernel/`, `shape/` | SPICE kernels and OBJ shape models (missing files are downloaded on the first run). |
| `output/<run>/` | Results of a run. `output/pri`, `output/sec` and `output/propagation_inputs.json` are the original notebook's results (affected by the bugs below), kept for reference. |
| `figures/<run>/` | Figures of a run (PDF) and `figure_numbers.json` (the numbers they show). |

---

## Quick start

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'          # once: exact package versions
julia --project=. scripts/run_tpm.jl config/hera_ops.toml    # ~8 min on a laptop, writes output/hera_ops/
python3 figures/make_figures.py output/hera_ops              # writes figures/hera_ops/*.pdf
```

Requirements: Julia ≥ 1.10 (developed on 1.11.5). The figures need Python 3 with `numpy`,
`pandas`, `matplotlib` ≥ 3.8, `scipy` and `fontTools`; Computer Modern comes from TeX Live
when it is installed. The decimation tool also needs `open3d`.

The notebook does the same steps interactively. It activates the project environment itself, so it
never modifies the global Julia environment.

---

## Configuration

One TOML file per run; paths are relative to the repository root.

| Table | Keys |
|---|---|
| `[run]` | `name`, `start_utc` (start of the product window), `duration_hours`, `spinup_secondary_rotations`, `steps_per_primary_rotation` (Δt = P₁ / this), `initial_temperature` (`"equilibrium"`: each facet at the equilibrium temperature of its mean sunlight over the first rotation, self-shadowing and eclipses included; or K), `deep_reset_rotations` (deep-layer resets in the first N spin-up rotations, see Convergence; default 0) |
| `[kernels]` | `dir`, `base_url`, `files` (relative to `dir` and to `base_url`) |
| `[frames]` | `primary`, `secondary` (the frames the shape models are given in), `inertial` |
| `[primary]`, `[secondary]` | `spice_name`, `naif_id`, `shape`, `shape_url` (optional), `bulk_density_kg_m3` or `mass_kg`, `subsurface_faces` (`"auto"` or a list of 1-based facet ids) |
| `[primary.thermal]`, `[secondary.thermal]` | `conductivity_W_m_K`, `density_kg_m3`, `heat_capacity_J_kg_K`, `reflectance_vis`, `reflectance_ir`, `emissivity` |
| `[grid]` | `z_max_m`, `n_depth` |
| `[model]` | `solver` (`CrankNicolson`, `ImplicitEuler`, `ExplicitEuler`), `self_shadowing`, `self_heating`, `mutual_shadowing`, `mutual_heating` |
| `[spacecraft]` (optional) | `spice_name`, `naif_id`, `kernels` (relative to `[kernels].dir` and `base_url`): a reference trajectory along which the infrared irradiance is evaluated for the summary and the figure; the infrared export does not need it |
| `[output]` | `dir` |

The rotation periods are measured from the kernels at the start epoch (P₁ from the Didymos frame
over one day, P₂ from the Dimorphos frame over five days). The run integrates the spin-up, then
the product window. Forces and torques are exported for the product window only.

---

## Hera data

**Kernels** (`config/hera_ops.toml`) are a subset of the ESA operational meta-kernel
`hera_ops_v182_20261105_002.tm`. All come from `https://spiftp.esac.esa.int/data/SPICE/HERA/kernels`.

| Kernel | Content |
|---|---|
| `fk/hera_v16.tf` | frames: `DIDYMOS_FIXED` (PCK), `DIMORPHOS_FIXED` (dynamic: +X toward Didymos), `DIDYMOS_CK`, `DIMORPHOS_CK` |
| `pck/hera_didymos_v06.tpc` | Didymos rotation, 3823.0088 °/day (P₁ = 2.2600 h) |
| `spk/didymos_fsp_000005_260701_270701_v01.bsp`, `spk/dimorphos_fsp_000005_…` | post-DART system and mutual orbit, 2026-07-01 to 2027-07-01 (P₂ = 11.367 h, separation 1.151 km) |
| `ck/didymos_fsp_000005_…bc`, `ck/dimorphos_fsp_000005_…bc` | orientation for the CK frames |
| `spk/de432s.bsp`, `lsk/naif0012.tls` | planets, leap seconds |
| `spk/hera_flp_000007_241007_270430_v02.bsp` | Hera's planned trajectory (heliocentric) from the planning meta-kernel `hera_plan_v182_20261105_001.tm`; the `[spacecraft]` reference trajectory |

The operational meta-kernel has no Hera trajectory past 2026-11-07, so the reference trajectory
comes from the planning set. Its Didymos solution (`flp_000007`) agrees with the `fsp_000005` one
used here to less than 1 m over the product window, so the two can be combined. On 2027-02-18
Hera is 5–10 km from Didymos in this plan.

The ESA SPICE Service replaces the `fsp_NNNNNN` files as the orbit solution improves. To update,
check `kernels/mk/hera_ops.tm` on the server and change the names in the configuration. The run
downloads whatever is missing.

**Frames.** The SPC shape models are given in `DIDYMOS_FIXED` / `DIMORPHOS_FIXED` (their DSK
headers say so), which is why the TPM uses these frames. At 2027-02-18, `DIMORPHOS_CK` agrees with
`DIMORPHOS_FIXED` to 0.03°. `DIDYMOS_CK` puts the pole on the mutual-orbit normal, 2.8° from
the PCK pole, with a prime meridian about 111° away. Using `DIDYMOS_CK` would need a shape model
given in that frame.

**Shapes.** These are the post-DART SPC models `g_01165mm_spc_obj_didy_0000n00000_v003.obj` and
`g_00243mm_spc_obj_dimo_0000n00000_v004.obj`, 3,145,728 facets each. `tools/decimate_shape.py`
decimated them to 4000 and 3000 facets (quadric decimation, outward winding checked). Volume
changes: −0.30 % (Didymos, r_eq = 364.7 m) and −0.63 % (Dimorphos, r_eq = 74.7 m). The full
models (`shape/raw/`) are not tracked.

```sh
python3 tools/decimate_shape.py shape/raw/g_01165mm_spc_obj_didy_0000n00000_v003.obj shape/didymos_spc_v003_4000f.obj --faces 4000
```

**Origin of the Didymos shape.** The volume centroid of the Didymos SPC v003 model sits at
(15.7, 42.5, −34.2) m in `DIDYMOS_FIXED`, **57 m from the frame origin**. This was checked on
the full 3.1 M-facet model, and the DSK puts the plates relative to the `DIDYMOS` ephemeris
point. The Dimorphos v004 centroid is 0.75 m off; the old models are centred. Forces do not
depend on the reference point. Torques do (`T_c = T_o − c × F`): about the centroid, which is the
centre of mass for a uniform density, the mean Didymos torque is about 3× smaller than about
the origin, and its rotation-mean spin component about 7× smaller. Every output therefore gives
both. Whether the `DIDYMOS` SPK point is meant to be the centre of mass of this shape is a
question for the Hera/DART shape team; it also shifts the mutual-shadowing geometry by up to
57 m out of 1151 m.

**Masses** are the shape volumes times `bulk_density_kg_m3`. The 2400 kg/m³ in
`hera_ops.toml` is an **assumption**: replace it with the Hera reference value, or give
`mass_kg`. Forces do not depend on it; accelerations scale as 1/m. The SCB loader can override
the masses without a rerun.

**Thermal parameters** are those of the original notebook (Michel et al. 2016; Naidu et al.
2020; Γ ≈ 403 tiu), the same for both bodies. Update them when Hera's thermal results are available.

---

## Outputs (`output/<run>/`)

| File | Columns / content | Units |
|---|---|---|
| `primary/`, `secondary/` `diagnostics.csv` | `time`, `absorbed_power`, `emitted_power`, `heat_content` (of the conducting layer, arbitrary zero); every step | s TDB, W, W, J |
| `primary/`, `secondary/` `thermal_force_torque.csv` | `time`, body-fixed `force_*`, `torque_*`, then `force_inertial_*`, `torque_inertial_*`, then `torque_centroid_*`, `torque_centroid_inertial_*` (about the volume centroid); every step | s, N, N m |
| `primary/`, `secondary/` `surface_temperature.csv` | `time`, `face_1` … `face_N`; last secondary rotation | s, K |
| `primary/`, `secondary/` `subsurface_temperature.csv` | `time`, `depth`, `face_<id>` for the stored facets | s, m, K |
| `system/relative_acceleration_rtn.csv` | `time`; `r_rel_*` (primary → secondary, inertial); `a_R`, `a_T`, `a_N` (secondary minus primary thermal acceleration, mutual-orbit RTN); `sun_dir_*`, `sun_dir_sec_*` (unit Sun direction in each body frame); `sun_distance` | s, m, m/s², –, m |
| `scb_thermal_recoil.json` | the Scarabaeus file (below), product window | |
| `scb_infrared.json`, `scb_infrared_<body>.f32` | infrared exitance of every facet, facet geometry, body centres and attitudes, and the irradiance along the reference trajectory (below); product window | |
| `propagation_inputs.json` | the original notebook's schema (`metadata`, `time_s`, per body `force/torque_bodyfixed`, `force/torque_inertial` as `{x,y,z}`, `E_in_W`, `E_out_W`), plus `torque_centroid_bodyfixed/inertial_Nm` and `volume_centroid_bodyfixed_m`; product window | s, N, N m, W |
| `run_summary.json` | configuration, windows, periods, heliocentric distance, shapes, masses, skin depths, per-rotation energy budget and force transient, convergence verdict, last-rotation mean forces and torques, relative RTN acceleration and the BYORP estimate, infrared along the reference trajectory (`infrared_on_spacecraft`) | |

`torque*` is about the body-fixed origin (the SPICE body centre) and `torque_centroid*` about
the volume centroid. Time is TDB seconds past J2000 everywhere.

### `scb_thermal_recoil.json` (format `didymos-tpm-scb`, version 1)

```text
format, format_version
metadata : description, tpm, model_flags, config, kernels, interpolation,
           rotation_period {primary, secondary, units}, time_step {value, units}, convergence
epochs   : {system: "TDB", units: "s", reference: "J2000", values: [n], utc_start, utc_end}
bodies   : {DIDYMOS: {...}, DIMORPHOS: {...}}, each with
    spice_name, naif_id, body_fixed_frame, shape_model, n_faces
    mass              : {value, units: "kg", source}
    force             : {frame: "J2000", units: "N",   values: [[x, y, z], ...]}
    torque            : {frame: "J2000", units: "N*m", about: "body-fixed origin", values: [...]}
    force_body_fixed  : {frame: <body frame>, units: "N", values: [...]}
    torque_body_fixed : {frame: <body frame>, units: "N*m", about, values: [...]}
    volume_centroid   : {frame: <body frame>, units: "m", value: [x, y, z], definition}
    torque_about_centroid, torque_about_centroid_body_fixed : as torque, about the volume centroid
    absorbed_power, emitted_power : {units: "W", values: [n]}
```

### `scb_infrared.json` (format `didymos-tpm-infrared`, version 1)

```text
format, format_version, frame ("J2000")
metadata : description, tpm, model_flags, config, kernels, field, interpolation, time_step
epochs   : as above (the product window)
bodies   : {DIDYMOS: {...}, DIMORPHOS: {...}}, each with
    naif_id, body_fixed_frame, shape_model, n_faces
    mass                 : {value, units: "kg", source}         (places the barycenter)
    faces                : {frame: <body frame>, units: "m", centers: [[x, y, z]] , normals: [[...]],
                            areas: {units: "m^2", values: [N]}}
    exitance             : {file: "scb_infrared_<body>.f32", dtype: "float32", byte_order: "little",
                            shape: [n, N], layout: "row-major (epoch, face)", units: "W/m^2", definition}
    center               : {frame: "J2000", units: "m", relative_to: "DIDYMOS", values: [[x, y, z]]}
    rotation_to_inertial : {from: <body frame>, to: "J2000", values: [[[r11, r12, r13], [..], [..]]]}
    emitted_power        : {units: "W", values: [n]}               (Σ exitance × area)
reference_trajectory : {spacecraft, naif_id, kernels,               (when [spacecraft] is set)
                        position: {frame, units: "m", relative_to: "DIDYMOS", values},
                        irradiance: {frame, units: "W/m^2", values: {DIDYMOS: [[..]], DIMORPHOS: [[..]]}},
                        solar_irradiance: {units: "W/m^2", values: [n]}}
```

The exitance is `ε σ T⁴ + R_ir F_rad`, the infrared leaving each facet. The scattered sunlight is
left out. The `.f32` files (~10 MB per body for a day) are not tracked in git: a run writes
them, and the loader says so when they are missing.

---

## Scarabaeus (SCB)

```python
import sys; sys.path.insert(0, "scb")
import scarabaeus as scb
from thermal_recoil import ThermalRecoil

recoil = ThermalRecoil("output/hera_ops/scb_thermal_recoil.json", masses={"DIMORPHOS": 4.3e9})
model = recoil.dynamic_model()     # name "ThermalRecoil", scale parameter "thermal_recoil_scale" (default 1)
force_model = scb.ForceModelTranslation(primary_body=dimorphos, custom_models=[model])
```

- The acceleration is `F / m` of the propagated body, looked up by its `spice_id` (or pass
  `target="DIMORPHOS"` when a proxy object is propagated), in km/s². It is rotated from J2000
  into the propagation frame with `SpiceManager.get_xfrm`.
- If the propagation origin is the other body of the binary, its own thermal acceleration is
  subtracted, so the relative orbit feels `a₂ − a₁`. For the system barycenter
  (`DIDYMOS_BARYCENTER`, 2065803) the subtracted term is `(F₁ + F₂)/(m₁ + m₂)`. Other origins get
  no indirect term. Turn this off with `include_origin_term=False`.
- `thermal_recoil_scale` can be estimated: add it to the state with
  `StateDefinition().custom_param("thermal_recoil_scale", body, ...)`.
- Values are interpolated linearly between the TPM steps (Δt = 113 s for `hera_ops`). Epochs outside
  the table raise `ThermalRecoil.EpochError` (no extrapolation), unless `outside="zero"`.
- The torques are available for attitude work as `recoil.torque(body, epoch, about="centroid")`
  or `about="origin"`; pick the point your spin dynamics are written about (see "Origin of the
  Didymos shape"). `ForceModelRotation` is not implemented in Scarabaeus yet.

`python -m pytest scb/test_thermal_recoil.py` checks the interpolation, units, origin terms and
errors on a synthetic table. In an environment where `scarabaeus` imports, it also checks the
`CustomDynamicModel`.

### Infrared pressure on a spacecraft

```python
from infrared import InfraredPressure

ir = InfraredPressure("output/hera_ops/scb_infrared.json")
model = ir.dynamic_model(area_m2=12.0, cr=1.0)   # name "AsteroidInfrared", scale parameter "infrared_scale"
force_model = scb.ForceModelTranslation(primary_body=hera, custom_models=[model])
```

- The field is the sum over the facets of both bodies, each a small Lambertian emitter:
  `E = Σⱼ Mⱼ Aⱼ cos θⱼ / (π ρⱼ²) ŝⱼ` over the facets that face the point. `E` is the irradiance
  vector [W/m²], pointing away from the bodies. It is evaluated at the propagated position, so
  the model depends on position; Scarabaeus takes the position partials by finite differences.
  One evaluation costs ~0.2 ms.
- The spacecraft is a cannonball: `a = C_R A E / (m c)`, with the infrared cross-section `area_m2`
  and the infrared coefficient `cr` (1 absorbing, up to 2 mirror). The mass comes from the
  spacecraft's mass profile, or pass `mass_kg`. For a plate model, take `ir.irradiance(epoch,
  position, origin)` and apply the plates' infrared properties.
- The propagation origin must be Didymos, Dimorphos or the system barycenter. The barycenter is
  placed with the file's masses, or with `InfraredPressure(..., masses={...})`.
- In time, exitance and body centres are interpolated linearly between the TPM steps. The
  attitudes turn at a constant rate between steps, which is exact for a uniform spin. Epochs
  outside the window raise `InfraredPressure.EpochError`, unless `outside="zero"`.
- `infrared_scale` can be estimated like `thermal_recoil_scale`.

`python -m pytest scb/test_infrared.py` checks the field against a uniformly glowing sphere, which
irradiates like `M (R/r)²`. It also checks the attitude and exitance interpolation, the three
origins, the errors and, when `output/hera_ops` exists, that the loader reproduces the pipeline's
own irradiance along the reference trajectory.

### Why not `scb.ThermalRadiation`

`scb.ThermalRadiation` is the recoil of the radiation a spacecraft emits. It sums
−(2/3) σ ε A T⁴ n̂ / (m c) over flat surfaces whose temperatures come from a table of off-Sun
angle and Sun distance. It is the model for Hera's own thermal re-radiation, with tables from the
spacecraft thermal analysis; this TPM does not produce those. It does not fit the asteroids:

- **It acts on the spacecraft.** `ForceModelTranslation` builds it for `primary_body` and divides
  by that spacecraft's mass. The surface normals turn with the spacecraft's `attitudeMode`
  (`CK`, `inertialFixedAttitude` or `nadirPointingSun`). Didymos facets in it would push Hera
  with an asteroid's force over Hera's mass.
- **A Sun-angle table cannot hold the thermal lag.** cos θ = ρ̂ · û☉ takes the same value in
  the morning and in the afternoon, so a table averages the two branches. Their difference is
  what drives YORP and BYORP. A table also cannot follow eclipses, shadows cast by other
  terrain, mutual heating or the seasonal change of the subsolar latitude. In the `hera_ops`
  window, Dimorphos loses 98 % of its absorbed power in Didymos's shadow.
- **It has no term for** the scattered sunlight and the photons re-absorbed by other facets,
  which ATPM includes in the force.

`python3 tools/table_model_check.py output/hera_ops` measures this on a finished run, over the last
secondary rotation. Torques are about the volume centroid. "Own ⟨a_T⟩" is −⟨F_y⟩/m₂ in
`DIMORPHOS_FIXED`, where −Y is along-track; the relative ⟨a_T⟩ in `run_summary.json` also holds
Didymos's term. The force error is rms|F − F_TPM| / mean|F_TPM| per step.

| Model | Didymos ⟨τ_z⟩ | Dimorphos ⟨τ_z⟩ | Dimorphos own ⟨a_T⟩ | Force error, Didymos / Dimorphos |
|-------|---------------|-----------------|---------------------|----------------------------------|
| TPM force | −8.64 × 10⁻² N m | +3.14 × 10⁻³ N m | −8.62 × 10⁻¹⁴ m/s² | — |
| Lambertian sum of the TPM temperatures | −9 % | −1 % | +2 % | 16 % / 11 % |
| One table per facet, angle from its normal | −19 % | +22 % | −26 % | 43 % / 36 % |
| One table per facet, angle from the normal turned by a fitted lag, lit and shadow tables | −15 % | −1 % | +2 % | 16 % / 11 % |

The tables are fitted to the same samples they are tested on, so they show the best a table can
do for this one day. Even the best one needs a lit and a shadow table for each of the 7000
facets, tuned to this day's geometry, to give back a force the TPM already exports as one vector
per step. The export therefore stays a
time table and enters SCB through `CustomDynamicModel`.

---

## Convergence

`run_summary.json` and the run log report, per secondary rotation and body:

- `E_emit/E_abs`: emitted over absorbed **energy** over the rotation;
- `heat_storage = ΔU/E_abs`: heat gained by the conducting layer;
- `energy_closure = (E_abs − E_emit − ΔU)/E_abs`: numerical energy conservation (≈ 10⁻⁴);
- `force_transient = |F̄_c − 2F̄_{c−1} + F̄_{c−2}| / |F̄_c|`: second difference of the
  rotation-mean inertial force. It removes the smooth drift of the geometry and keeps the memory
  of the initial temperature.

A run is **converged** when the force transient is below 10⁻³ and the closure below 0.5 % in
the last rotation. `E_emit/E_abs` need not be 1. The 0.5 m column with an insulated bottom
relaxes over z_max²/κ ≈ 30 days, and while the system recedes from the Sun (+0.4 %/day in
distance in Feb 2027) it keeps releasing heat.

Two things shorten the spin-up:

- The **equilibrium start** uses the TPM's own illumination, so eclipses are included.
- **Deep-layer resets** (`deep_reset_rotations`): at the end of each of the first N rotations,
  each facet's column is shifted so its bottom sits at the facet's rotation-mean surface
  temperature. With an insulated bottom, the periodic-state mean temperature is uniform with
  depth and equal to that value. An equilibrium start runs warm, because it ignores the T⁴
  non-linearity of the day–night cycle, and a reset moves the deep layer to the right level at once.

The resets do not conserve energy, so they are kept out of the last three rotations, and the
energy figure marks them. In `hera_ops`, after 3 resets the heat storage is −0.3 % per
rotation for both bodies, which is the recession alone (without resets it was −0.8 % and −2.3 %).
The exported mean forces changed by less than 0.7 %.

---

## Figures (`figures/<run>/`)

These follow the shared style guide (`figstyle.py`): Computer Modern text at 6–8 pt, drawn at
the printed width (6.50 in = AIAA `\textwidth`, or 0.49 of it), and Okabe-Ito colours (Didymos
blue, Dimorphos vermillion, vector components violet/green/olive). Legends sit above the data,
grey marks ranges and tolerances, and output is vector PDF.

| Figure | Content |
|---|---|
| `energy_balance.pdf` | absorbed/emitted power; per-rotation energy budget (E_emit/E_abs − 1 against the heat released by the subsurface); force transient against its tolerance |
| `surface_temperature.pdf` | diurnal surface temperature of the stored facets (lat, lon given), area-weighted mean, range of all facets |
| `subsurface_temperature.pdf` | temperature against depth at four phases of each body's own rotation, over the daily range |
| `temperature_statistics.pdf` | area-weighted mean, peak, minimum, range |
| `thermal_force_torque.pdf` | body-fixed force and torque over the product window |
| `relative_acceleration_rtn.pdf` | Dimorphos-minus-Didymos thermal acceleration in RTN, last-rotation means, BYORP estimate |
| `infrared_on_spacecraft.pdf` | infrared irradiance of each body and in total along the reference trajectory, and the spacecraft's distance to the bodies (runs with `[spacecraft]`) |
| `shape_<body>.pdf`, `temperature_map_<body>_<instant>.pdf` | shapes by radius; temperature at peak insolation and in eclipse, one colour scale, camera on the Sun's side |

---

## Fixes relative to the original notebook

| Problem | Effect | Fix |
|---|---|---|
| `Pkg.add(url=…#v0.0.7)` did not pin anything: the Manifest resolved ATPM `main` (0.2.0-DEV) in the global environment, and the notebook flipped AsteroidShapeModels between `main` and 0.5.1 on each run | not reproducible | `Project.toml` + `Manifest.toml`, ATPM pinned to 0.3.1 |
| ATPM 0.2.0-DEV summed only the radial part of each facet force (fixed upstream in v0.3.1, PR #232) | measured on the original outputs: per step, Didymos 2.9 % low and up to 3.4° off; Dimorphos −12 % to +21 % and up to 17° off. The rotation mean of Dimorphos in its own (synchronous, orbit-locked) frame, which drives BYORP, was 11 % low and 14° off | v0.3.1 |
| Convergence was the mean of the instantaneous `E_out/E_in` | 6.8 × 10⁷ for Dimorphos (eclipse: E_in → 0.013 W); the real per-rotation ratio of Didymos was still 0.96 after 5 rotations from 240 K | energy budget with heat storage, force-transient criterion, equilibrium start, spin-up before the product window |
| Pre-DART kernels (`hera_v10.tf`, `didymos_gmv` SPK: P₂ = 11.92 h, 1.19 km) and hard-coded periods (2.2593 h, 11.93 h) | wrong mutual orbit and eclipse timing for Hera | Hera ops kernels (P₂ = 11.367 h, 1.151 km), periods read from the kernels |
| Old radar / ellipsoid shape models | pre-Hera geometry | post-DART SPC models, decimated |
| Secondary thermal cell overwrote `k, ρ, Cₚ, …` | primary skin depth and JSON metadata used the secondary's values | per-body parameters |
| Subsurface plot used the primary's depth grid for both bodies; the profiles at t = 0 and t = P₂ of the secondary are the same phase | misleading plot | profiles at four phases of each body's own period |
| Cycle means over `nsteps + 1` samples (duplicate end point) | small bias | k samples per rotation |
| Facets 1, 2, 3, 4 picked for the temperature curves | all near one spot (Didymos +82° latitude) | `"auto"`: facets nearest (0°, 0/90/180/270°) and (±45°, 0°) |
| `JSON.print(io, doc, 2)` | fails with JSON.jl 1.x | `JSON.json(io, doc; pretty=1)` |
| `thermal_force.csv` (per-facet forces) at 99.99 MB | at GitHub's 100 MB file limit | not written; per-step net force and torque instead |

---

## Limitations

- The mutual-heating sum of the package has no occlusion test between the bodies, and it costs
  N₁ × N₂ pair evaluations per step (most of the run time).
- The insulated bottom at z_max = 0.5 m holds the diurnal wave (≈ 14 e-folding depths for
  Dimorphos) but not the seasonal one. For arcs of weeks, chain runs at successive epochs.
- Same thermal parameters on both bodies, no roughness, no regolith/boulder variation.
- Facets in permanent shadow (polar night at this season, ~1.5 % of the facets) stay near
  the start floor (0.5 × the body's mean temperature, ≈ 99 K). Their true temperature depends
  on the seasonal history. They radiate ~5 W/m², so their effect on the force is negligible.
- The mean-flux start, resets and convergence measures assume a uniform time step.
- Infrared field: facets hidden from the spacecraft by other facets, or by the other body, still
  count (exact for a convex body). Each facet is a point source, valid many facet sizes (~20 m)
  from the surface. The spacecraft is a cannonball unless the user applies a plate model to
  `irradiance`. The scattered sunlight (`R_vis` = 0.059, about 6 % of the infrared power) is not
  in the export.

---

## References

- Michel, P., et al. (2016). *Science case for the Asteroid Impact Mission (AIM).* Adv. Space Res.
- Naidu, S. P., et al. (2020). *Radar observations and a physical model of binary near-Earth
  asteroid 65803 Didymos.* Icarus.
- ESA Hera SPICE kernel dataset (ESAC SPICE Service).
- Astroshaper: `AsteroidThermoPhysicalModels.jl` and `AsteroidShapeModels.jl`.

---

## License

Released under the MIT License — see [`LICENSE`](LICENSE).

The SPICE kernels and shape models downloaded at runtime are products of ESA / the Hera project
and are subject to their own terms; they are not covered by this repository's license.
