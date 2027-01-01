"""
    DidymosTPM

Binary thermophysical model (TPM) of (65803) Didymos–Dimorphos, driven by the Hera SPICE
kernels, with exports for orbit/attitude propagation (generic JSON and a Scarabaeus/SCB file).

A run is described by one TOML file in `config/` (see `config/hera_ops.toml`):

    using DidymosTPM
    cfg = DidymosTPM.load_config("config/hera_ops.toml")
    res = DidymosTPM.run_tpm(cfg)        # downloads missing data, runs the TPM, writes output/<name>/

or headless: `julia --project=. scripts/run_tpm.jl config/hera_ops.toml`.

The TPM itself is `AsteroidThermoPhysicalModels.jl`, pinned to v0.3.1 in `Project.toml`.
The time loop is written out here (it is the loop of the package's `solve`) because `solve`
stores net forces only at the temperature-output epochs, while propagation needs them at
every step. It uses package internals (`_build_binary_state`, `update_flux_all!`,
`update_thermal_force!`, `update_temperature!`), hence the exact version pin.
"""
module DidymosTPM

using AsteroidThermoPhysicalModels
using AsteroidShapeModels
using SPICE
using StaticArrays
using LinearAlgebra
using Statistics
using Dates
using Downloads
using Printf
import JSON
import TOML

const ATPM = AsteroidThermoPhysicalModels

"Repository root (paths in a configuration file are relative to it)."
const ROOT = normpath(joinpath(@__DIR__, ".."))

const SOLAR_CONST = ATPM.SOLAR_CONST  # W/m² at 1 au, the value the TPM uses
const σ_SB = ATPM.σ_SB
const AU_M = 149_597_870_700.0

# ╔═══════════════════════════════════════════════════════════════════╗
# ║                        Configuration                              ║
# ╚═══════════════════════════════════════════════════════════════════╝

"""
    load_config(path) -> Dict

Read a run configuration (TOML). Relative paths inside it are resolved against the repository
root, not against the working directory.
"""
function load_config(path::AbstractString)
    cfg = TOML.parsefile(path)
    cfg["_config_path"] = abspath(path)
    for key in ("run", "kernels", "frames", "primary", "secondary", "grid", "model", "output")
        haskey(cfg, key) || error("Configuration $path has no [$key] table.")
    end
    return cfg
end

rootpath(p::AbstractString) = isabspath(p) ? p : joinpath(ROOT, p)

# ╔═══════════════════════════════════════════════════════════════════╗
# ║                     Data download (kernels, shapes)               ║
# ╚═══════════════════════════════════════════════════════════════════╝

"""
    download_checked(url, filepath) -> filepath

Download `url` to `filepath`, refusing HTML error/login pages (a server that answers with a
page instead of the file would otherwise leave junk that fails later with a cryptic SPICE error).
The file is written to `filepath * ".part"` first and renamed, so an interrupted download never
leaves a truncated kernel behind.
"""
function download_checked(url::AbstractString, filepath::AbstractString)
    mkpath(dirname(filepath))
    tmp = filepath * ".part"
    Downloads.download(url, tmp)
    head = open(io -> String(read(io, min(filesize(tmp), 64))), tmp)
    if startswith(lstrip(head), "<")
        rm(tmp; force=true)
        error("Got an HTML page instead of a data file from:\n  $url")
    end
    mv(tmp, filepath; force=true)
    return filepath
end

"Kernels of the optional `[spacecraft]` table (reference trajectory), relative to `kernels.dir`."
spacecraft_kernels(cfg) = haskey(cfg, "spacecraft") ? String.(get(cfg["spacecraft"], "kernels", String[])) : String[]

"Download every kernel and shape model of `cfg` that is not on disk yet."
function fetch_data(cfg)
    base = cfg["kernels"]["base_url"]
    for f in vcat(cfg["kernels"]["files"], spacecraft_kernels(cfg))
        path = rootpath(joinpath(cfg["kernels"]["dir"], f))
        isfile(path) || (@info "Downloading kernel $f"; download_checked("$base/$f", path))
    end
    for body in ("primary", "secondary")
        b = cfg[body]
        path = rootpath(b["shape"])
        isfile(path) && continue
        url = get(b, "shape_url", "")
        isempty(url) && error("Shape model $(b["shape"]) is missing and the configuration gives " *
                              "no shape_url. Build it with tools/decimate_shape.py (see README).")
        @info "Downloading shape model $(basename(path))"
        download_checked(url, path)
    end
end

"Absolute paths of the kernels of `cfg`, in load order."
kernel_paths(cfg) = [rootpath(joinpath(cfg["kernels"]["dir"], f)) for f in cfg["kernels"]["files"]]

"Load the kernels of `cfg` (clearing the pool first)."
function furnish(cfg)
    SPICE.kclear()
    for p in kernel_paths(cfg)
        SPICE.furnsh(p)
    end
end

# ╔═══════════════════════════════════════════════════════════════════╗
# ║                          Geometry                                 ║
# ╚═══════════════════════════════════════════════════════════════════╝

"""
    rotation_period(frame, et0; span=2*86400.0, step=60.0) -> P [s]

Mean rotation period of `frame` with respect to J2000, measured from the kernels: the angle of
the frame's +X axis about its +Z axis (both at `et0`) is sampled every `step` seconds over
`span`, unwrapped, and fitted with a straight line. For DIMORPHOS_FIXED (a two-vector frame
locked to the Didymos direction) this is the mutual-orbit period; for DIDYMOS_FIXED it is the
PCK spin period. Using the kernels instead of a typed-in period keeps the time grid, the
cycle averages and the skin depths consistent with the geometry the TPM actually sees.
"""
function rotation_period(frame::AbstractString, et0::Real; span::Real=2 * 86400.0, step::Real=60.0)
    ets = et0:step:(et0 + span)
    R0 = SPICE.pxform(frame, "J2000", et0)
    z = R0[:, 3]
    e1 = normalize(R0[:, 1])
    e2 = cross(z, e1)
    θ = map(ets) do et
        x = SPICE.pxform(frame, "J2000", et)[:, 1]
        atan(dot(x, e2), dot(x, e1))
    end
    for i in 2:length(θ)  # unwrap
        d = θ[i] - θ[i-1]
        θ[i] -= 2π * round(d / 2π)
    end
    t = collect(ets) .- et0
    slope = sum((t .- mean(t)) .* (θ .- mean(θ))) / sum((t .- mean(t)) .^ 2)
    return 2π / abs(slope)
end

"""
    time_grid(cfg, P₁, P₂) -> (times, i_start, i_end, Δt)

Uniform grid of ephemeris times [s TDB past J2000]. The step is `P₁ / steps_per_primary_rotation`
(the fast rotator sets the resolution). The grid starts `spinup_secondary_rotations × P₂` before
the product window `[start_utc, start_utc + duration_hours]`, whose first epoch is exactly on the
grid; `times[i_start:i_end]` is the window exported for propagation.
"""
function time_grid(cfg, P₁, P₂)
    r = cfg["run"]
    et0 = SPICE.utc2et(r["start_utc"])
    Δt = P₁ / r["steps_per_primary_rotation"]
    n_spin = ceil(Int, r["spinup_secondary_rotations"] * P₂ / Δt)
    duration = r["duration_hours"] * 3600.0
    duration ≥ P₂ || error("duration_hours must cover at least one rotation of the secondary " *
                           "($(round(P₂ / 3600, digits=2)) h): the temperature maps use the last one.")
    n_prod = ceil(Int, duration / Δt)
    times = [et0 + k * Δt for k in -n_spin:n_prod]
    return times, n_spin + 1, length(times), Δt
end

"""
    build_ephemerides(cfg, times) -> NamedTuple

Geometry at every epoch, in metres, from the loaded kernels:

- `r_sun` : Sun in the primary body-fixed frame (light-time-free geometric position)
- `r_sec` : secondary centre in the primary body-fixed frame
- `R_p2s` : rotation primary body-fixed → secondary body-fixed
- `R_p2i`, `R_s2i` : body-fixed → inertial rotations of the two bodies
"""
function build_ephemerides(cfg, times)
    fp = cfg["frames"]["primary"]
    fs = cfg["frames"]["secondary"]
    fi = cfg["frames"]["inertial"]
    np = cfg["primary"]["spice_name"]
    ns = cfg["secondary"]["spice_name"]
    pos(tgt, et) = SVector{3}(SPICE.spkpos(tgt, et, fp, "NONE", np)[1]) * 1000.0
    rot(a, b, et) = SMatrix{3,3}(SPICE.pxform(a, b, et))
    return (
        r_sun = [pos("SUN", et) for et in times],
        r_sec = [pos(ns, et) for et in times],
        R_p2s = [rot(fp, fs, et) for et in times],
        R_p2i = [rot(fp, fi, et) for et in times],
        R_s2i = [rot(fs, fi, et) for et in times],
    )
end

"""
    spacecraft_trajectory(cfg, ets) -> NamedTuple or nothing

Reference trajectory of the spacecraft of the optional `[spacecraft]` table: its position
relative to the primary in the inertial frame [m] at `ets`, from the table's kernels loaded on
top of the run's. `nothing` when the configuration has no `[spacecraft]` table.
"""
function spacecraft_trajectory(cfg, ets)
    haskey(cfg, "spacecraft") || return nothing
    s = cfg["spacecraft"]
    paths = [rootpath(joinpath(cfg["kernels"]["dir"], f)) for f in spacecraft_kernels(cfg)]
    foreach(SPICE.furnsh, paths)
    fi, np = cfg["frames"]["inertial"], cfg["primary"]["spice_name"]
    try
        pos = [SVector{3}(SPICE.spkpos(s["spice_name"], et, fi, "NONE", np)[1]) * 1000.0 for et in ets]
        return (name = s["spice_name"], naif_id = s["naif_id"], kernels = spacecraft_kernels(cfg), position = pos)
    catch err
        error("Reference trajectory of $(s["spice_name"]) over the product window: $(sprint(showerror, err))\n" *
              "Check that [spacecraft].kernels cover the product window, or remove the [spacecraft] table.")
    finally
        foreach(SPICE.unload, paths)
    end
end

# ╔═══════════════════════════════════════════════════════════════════╗
# ║                        Shapes and problem                         ║
# ╚═══════════════════════════════════════════════════════════════════╝

"Load the OBJ of a body (km → m), with the visibility graph and BVH the TPM needs."
function load_body_shape(b)
    load_shape_obj(rootpath(b["shape"]); scale=1000, with_face_visibility=true, with_bvh=true)
end

function thermo_params(b)
    t = b["thermal"]
    ThermoParams(
        conductivity    = Float64(t["conductivity_W_m_K"]),
        density         = Float64(t["density_kg_m3"]),
        heat_capacity   = Float64(t["heat_capacity_J_kg_K"]),
        reflectance_vis = Float64(t["reflectance_vis"]),
        reflectance_ir  = Float64(t["reflectance_ir"]),
        emissivity      = Float64(t["emissivity"]),
    )
end

grid_params(cfg) = GridParams(; z_max=Float64(cfg["grid"]["z_max_m"]), n_depth=Int(cfg["grid"]["n_depth"]))

"Body mass [kg]: `mass_kg` if given, else `bulk_density_kg_m3` × shape volume."
function body_mass(b, shape)
    haskey(b, "mass_kg") && return Float64(b["mass_kg"]), "configuration (mass_kg)"
    ρ = Float64(b["bulk_density_kg_m3"])
    return ρ * polyhedron_volume(shape), "bulk_density_kg_m3 × shape volume ($(ρ) kg/m³)"
end

"""
    volume_centroid(shape) -> SVector{3}

Volume centroid of the closed shape [m] in its body-fixed frame: the centre of mass for a
uniform density. The SPC model of Didymos (v003) has it 57 m from the frame origin, so torques
are exported about both points (`torque_about_centroid = torque - c × force`).
"""
function volume_centroid(shape)
    V, c = 0.0, zero(SVector{3,Float64})
    for f in shape.faces
        a, b, d = shape.nodes[f[1]], shape.nodes[f[2]], shape.nodes[f[3]]
        v = dot(a, cross(b, d)) / 6
        V += v
        c += v * (a + b + d) / 4
    end
    return c / V
end

"Torque about the volume centroid `c` from the torque `T` about the origin and the force `F`."
centroid_torque(T, F, c) = [T[i] - cross(c, F[i]) for i in eachindex(T)]

"""
    subsurface_faces(b, shape) -> Vector{Int}

Faces whose temperature-depth profiles are stored: the configured list, or for "auto" the faces
closest to (lat, lon) = (0,0), (0,90), (0,180), (0,270), (+45,0), (-45,0) in the body frame.
"""
function subsurface_faces(b, shape)
    sel = get(b, "subsurface_faces", "auto")
    sel isa AbstractVector && return Int.(sel)
    targets = ((0, 0), (0, 90), (0, 180), (0, 270), (45, 0), (-45, 0))
    dirs = normalize.(shape.face_centers)
    ids = Int[]
    for (lat, lon) in targets
        u = SVector(cosd(lat) * cosd(lon), cosd(lat) * sind(lon), sind(lat))
        push!(ids, argmax([dot(d, u) for d in dirs]))
    end
    return unique(ids)
end

"""
    mean_solar_flux!(state, ephem, idx) -> (F₁, F₂)

Per-face solar flux [W/m²] of both bodies averaged over the steps `idx`, computed by the TPM's
own illumination (self-shadowing and, when enabled, mutual shadowing, i.e. eclipses). It
overwrites the solar flux held by `state`, which the first `update_flux_all!` recomputes.
"""
function mean_solar_flux!(state, ephem, idx)
    F₁ = zeros(length(state.primary.flux_sun))
    F₂ = zeros(length(state.secondary.flux_sun))
    for i in idx
        r☉₁, r₁₂, R₁₂ = ephem.r_sun[i], ephem.r_sec[i], ephem.R_p2s[i]
        r☉₂ = R₁₂ * (r☉₁ - r₁₂)   # the transformations of ATPM.update_flux_all!
        ATPM.update_flux_sun!(state, r☉₁, r☉₂, r₁₂, -R₁₂ * r₁₂, R₁₂, R₁₂')
        F₁ .+= state.primary.flux_sun
        F₂ .+= state.secondary.flux_sun
    end
    return F₁ ./ length(idx), F₂ ./ length(idx)
end

"""
    initial_temperature(F, tp, grid) -> Matrix (n_depth, n_face)

Depth-uniform start at each face's radiative-equilibrium temperature for its mean absorbed
solar flux `F` (from `mean_solar_flux!`), `T = ((1 - R_vis) F / (ε σ))^(1/4)`. With an
insulating lower boundary the deep temperature relaxes on the diffusion time z_max²/κ
(≈ 30 days for 0.5 m), so a uniform guess (the old notebook used 240 K) leaves the run
drifting for many rotations. Starting each face near its own mean temperature, eclipses and
self-shadowing included, removes most of that drift. Faces in permanent shadow are floored at
0.5 × the body's mean.
"""
function initial_temperature(F, tp, grid)
    pick(v, i) = length(v) == 1 ? v[1] : v[i]
    T = [((1 - pick(tp.reflectance_vis, i)) * F[i] / (pick(tp.emissivity, i) * σ_SB))^(1 / 4)
         for i in eachindex(F)]
    T = max.(T, 0.5 * mean(T))
    return repeat(T', grid.n_depth, 1)
end

"""
    reset_deep_layer!(st, Ts_mean, Tb_mean)

Spin-up accelerator. In the periodic state of a column with an insulated bottom, the mean
conductive flux is zero at every depth, so the time-mean temperature is uniform with depth
and equal to the time-mean surface temperature. Shift each face's whole column by
`Ts_mean - Tb_mean` (rotation means of the surface and bottom temperatures) to move the deep
layer to that state at once instead of over z_max²/κ (≈ 30 days). The equilibrium start
overestimates the deep temperature (it ignores the T⁴ nonlinearity of the day–night cycle),
most for the slow rotator. Energy is not conserved at a reset, so resets are limited to the
early spin-up (`run.deep_reset_rotations`).
"""
function reset_deep_layer!(st, Ts_mean, Tb_mean)
    st.temperature .+= (Ts_mean .- Tb_mean)'
    return st
end

# ╔═══════════════════════════════════════════════════════════════════╗
# ║                             Run                                   ║
# ╚═══════════════════════════════════════════════════════════════════╝

"""
    run_tpm(cfg; show_progress=true) -> NamedTuple

Download missing data, build the geometry from the kernels, run the binary TPM over spin-up +
product window, and write every output of the run to `output.dir` (see `write_outputs`).
"""
function run_tpm(cfg; show_progress::Bool=true)
    fetch_data(cfg)
    furnish(cfg)

    r = cfg["run"]
    et0 = SPICE.utc2et(r["start_utc"])
    fp, fs = cfg["frames"]["primary"], cfg["frames"]["secondary"]
    P₁ = rotation_period(fp, et0; span=86400.0)
    P₂ = rotation_period(fs, et0; span=5 * 86400.0)
    times, i_start, i_end, Δt = time_grid(cfg, P₁, P₂)
    ephem = build_ephemerides(cfg, times)
    spacecraft = spacecraft_trajectory(cfg, times[i_start:i_end])
    r_helio_au = norm(ephem.r_sun[i_start]) / AU_M
    utc(et) = SPICE.et2utc(et, :ISOC, 3)
    run_window_utc = (utc(times[1]), utc(times[end]))
    SPICE.kclear()

    @info @sprintf("P₁ = %.5f h (%s), P₂ = %.5f h (%s), Δt = %.2f s, %d steps (%d spin-up), r = %.4f au",
                   P₁ / 3600, fp, P₂ / 3600, fs, Δt, length(times), i_start - 1, r_helio_au)

    shape1 = load_body_shape(cfg["primary"])
    shape2 = load_body_shape(cfg["secondary"])
    tp1, tp2 = thermo_params(cfg["primary"]), thermo_params(cfg["secondary"])
    grid = grid_params(cfg)
    m = cfg["model"]
    prob1 = SingleAsteroidThermoPhysicalProblem(shape1, tp1, grid;
        with_self_shadowing = m["self_shadowing"], with_self_heating = m["self_heating"],
        upper_boundary_condition = RadiationBoundaryCondition(),
        lower_boundary_condition = InsulationBoundaryCondition())
    prob2 = SingleAsteroidThermoPhysicalProblem(shape2, tp2, grid;
        with_self_shadowing = m["self_shadowing"], with_self_heating = m["self_heating"],
        upper_boundary_condition = RadiationBoundaryCondition(),
        lower_boundary_condition = InsulationBoundaryCondition())
    problem = BinaryAsteroidThermoPhysicalProblem(prob1, prob2;
        with_mutual_shadowing = m["mutual_shadowing"], with_mutual_heating = m["mutual_heating"])

    algorithm = Dict("CrankNicolson" => CrankNicolson(), "ImplicitEuler" => ImplicitEuler(),
                     "ExplicitEuler" => ExplicitEuler())[m["solver"]]
    state = ATPM._build_binary_state(problem, algorithm)

    # Initial temperatures from the mean sunlight of the first secondary rotation (every step)
    if r["initial_temperature"] == "equilibrium"
        n_rot = min(length(times), round(Int, P₂ / Δt))
        F1, F2 = mean_solar_flux!(state, ephem, 1:n_rot)
        T1, T2 = initial_temperature(F1, tp1, grid), initial_temperature(F2, tp2, grid)
    else
        T1 = T2 = Float64(r["initial_temperature"])
    end
    ATPM.init_temperature!(state, T1, T2)

    # Temperatures are stored over the last secondary rotation of the run
    i_T = findfirst(≥(times[end] - P₂ - 0.5Δt), times)
    save_T = i_T:length(times)
    faces1 = subsurface_faces(cfg["primary"], shape1)
    faces2 = subsurface_faces(cfg["secondary"], shape2)
    n = length(times)
    rec = Dict(
        b => (absorbed = zeros(n), emitted = zeros(n), heat = zeros(n),
              force = zeros(SVector{3,Float64}, n), torque = zeros(SVector{3,Float64}, n),
              T_surf = zeros(length(s.faces), length(save_T)),
              T_sub = Dict(f => zeros(grid.n_depth, length(save_T)) for f in fl),
              M_ir = zeros(Float32, length(s.faces), i_end - i_start + 1))  # product window
        for (b, s, fl) in ((:primary, shape1, faces1), (:secondary, shape2, faces2)))

    # Deep-layer resets: at the end of each of the first `n_reset` secondary rotations, shift
    # every face's column so that its bottom temperature equals the face's rotation-mean surface
    # temperature (see `reset_deep_layer!`). Kept clear of the last three rotations, which the
    # convergence measures compare.
    k_rot = round(Int, P₂ / Δt)
    n_cyc = (length(times) - 1) ÷ k_rot
    n_reset = clamp(Int(get(r, "deep_reset_rotations", 0)), 0, max(n_cyc - 3, 0))
    acc = Dict(:primary => (zeros(length(shape1.faces)), zeros(length(shape1.faces))),
               :secondary => (zeros(length(shape2.faces)), zeros(length(shape2.faces))))

    t_wall = time()
    next_report = t_wall + 30
    for i in eachindex(times)
        ATPM.update_flux_all!(state, ephem.r_sun[i], ephem.r_sec[i], ephem.R_p2s[i])
        ATPM.update_thermal_force!(state)
        for (b, st) in ((:primary, state.primary), (:secondary, state.secondary))
            R = rec[b]
            R.absorbed[i] = ATPM.integrate_absorbed_power(st)
            R.emitted[i]  = ATPM.integrate_emitted_power(st)
            R.heat[i]     = heat_content(st, grid.Δz)
            R.force[i]    = SVector{3}(st.force)
            R.torque[i]   = SVector{3}(st.torque)
            i ≥ i_start && ir_exitance!(view(R.M_ir, :, i - i_start + 1), st)
            if i ≥ i_T
                k = i - i_T + 1
                R.T_surf[:, k] .= @view st.temperature[begin, :]
                for (f, Tz) in R.T_sub
                    Tz[:, k] .= @view st.temperature[:, f]
                end
            end
            if i ≤ n_reset * k_rot
                Ts, Tb = acc[b]
                Ts .+= @view st.temperature[begin, :]
                Tb .+= @view st.temperature[end, :]
                if i % k_rot == 0
                    reset_deep_layer!(st, Ts ./ k_rot, Tb ./ k_rot)
                    fill!(Ts, 0.0); fill!(Tb, 0.0)
                end
            end
        end
        if show_progress && time() > next_report
            el = time() - t_wall
            @info @sprintf("step %d / %d  (%.0f s elapsed, ~%.0f s left)", i, n, el, el / i * (n - i))
            next_report = time() + 30
        end
        i == n && break
        ATPM.update_temperature!(state, times[i+1] - times[i])
    end
    wall = time() - t_wall
    @info @sprintf("TPM finished in %.1f s", wall)

    mass1, mass1_src = body_mass(cfg["primary"], shape1)
    mass2, mass2_src = body_mass(cfg["secondary"], shape2)
    res = (
        cfg = cfg, times = times, i_start = i_start, i_end = i_end, Δt = Δt, P₁ = P₁, P₂ = P₂,
        save_T = save_T, ephem = ephem, rec = rec, grid = grid, wall_s = wall,
        r_helio_au = r_helio_au, run_window_utc = run_window_utc,
        shapes = (primary = shape1, secondary = shape2),
        faces = (primary = faces1, secondary = faces2),
        mass = (primary = (mass1, mass1_src), secondary = (mass2, mass2_src)),
        thermo = (primary = tp1, secondary = tp2),
        centroid = (primary = volume_centroid(shape1), secondary = volume_centroid(shape2)),
        n_reset = n_reset,
        spacecraft = spacecraft,
    )
    write_outputs(res)
    return res
end

# ╔═══════════════════════════════════════════════════════════════════╗
# ║                          Diagnostics                              ║
# ╚═══════════════════════════════════════════════════════════════════╝

"""
    heat_content(st, Δz) -> Float64

Heat content of the conducting layer of one body [J], `Σᵢ ρᵢ Cᵢ Aᵢ ∫ Tᵢ(z) dz` over the depth
grid (trapezoid rule), from an arbitrary zero. Its change over a rotation closes the energy
budget: `E_abs - E_emit = ΔU`.
"""
function heat_content(st, Δz)
    T = st.temperature
    tp = st.problem.thermo_params
    A = st.problem.shape.face_areas
    nz = size(T, 1)
    pick(v, i) = length(v) == 1 ? v[1] : v[i]
    U = 0.0
    for i in axes(T, 2)
        s = 0.5 * (T[1, i] + T[nz, i])
        for z in 2:nz-1
            s += T[z, i]
        end
        U += pick(tp.density, i) * pick(tp.heat_capacity, i) * A[i] * s * Δz
    end
    return U
end

"""
    cycle_energy_budget(res, body) -> (ratio, storage, closure)

Energy budget of each full secondary rotation from the start of the run (k = P₂/Δt steps):

- `ratio`   = E_emit / E_abs, emitted over absorbed ENERGY (∫P dt over the rotation)
- `storage` = ΔU / E_abs, heat gained (> 0) or released (< 0) by the subsurface
- `closure` = (E_abs - E_emit - ΔU) / E_abs, the numerical energy-conservation residual

`ratio` = 1 only in a stationary periodic state. With an insulated bottom at z_max the column
relaxes on z_max²/κ (≈ 30 days for 0.5 m), and while the system recedes from the Sun the
column keeps releasing heat, so `ratio` stays a little above 1 (`storage` < 0) even after the
surface (and the force) has converged: judge convergence by `force_transient`, and the
numerics by `closure`. The mean of the instantaneous ratio P_emit/P_abs (the old notebook's
metric) diverges for Dimorphos: in a total eclipse P_abs → 0 while the surface still radiates.
"""
function cycle_energy_budget(res, body)
    R = res.rec[body]
    k = round(Int, res.P₂ / res.Δt)
    n_cyc = (length(res.times) - 1) ÷ k
    ratio, storage, closure = zeros(n_cyc), zeros(n_cyc), zeros(n_cyc)
    for c in 1:n_cyc
        idx = (c-1)*k+1:c*k
        Δt = [res.times[i+1] - res.times[i] for i in idx]
        E_abs = sum(R.absorbed[idx] .* Δt)
        E_emit = sum(R.emitted[idx] .* Δt)
        ΔU = R.heat[c*k+1] - R.heat[(c-1)*k+1]
        ratio[c] = E_emit / E_abs
        storage[c] = ΔU / E_abs
        closure[c] = (E_abs - E_emit - ΔU) / E_abs
    end
    return (ratio = ratio, storage = storage, closure = closure)
end

"Emitted over absorbed energy per secondary rotation (see `cycle_energy_budget`)."
cycle_energy_ratio(res, body) = cycle_energy_budget(res, body).ratio

"Rotation means (k = P₂/Δt samples each, from the start of the run) of the inertial force [N]."
function cycle_mean_force(res, body)
    R = res.rec[body]
    Rs = body == :primary ? res.ephem.R_p2i : res.ephem.R_s2i
    k = round(Int, res.P₂ / res.Δt)
    n_cyc = (length(res.times) - 1) ÷ k
    return [mean(Rs[i] * R.force[i] for i in (c-1)*k+1:c*k) for c in 1:n_cyc]
end

"""
    force_transient(res, body) -> Vector

Spin-up transient left in the rotation-mean inertial force, `|F̄ᶜ - 2F̄ᶜ⁻¹ + F̄ᶜ⁻²| / |F̄ᶜ|`
for rotations c = 3, 4, ... The second difference removes the smooth drift of the geometry
(heliocentric distance, Sun direction), which is physical, and keeps the decaying memory of
the initial temperature. Converged: below 1e-3 for both bodies.
"""
function force_transient(res, body)
    F = cycle_mean_force(res, body)
    return [norm(F[c] - 2F[c-1] + F[c-2]) / norm(F[c]) for c in 3:length(F)]
end

"Convergence tolerances: force transient (relative) and energy closure (relative)."
const TOL_FORCE_TRANSIENT = 1e-3
const TOL_ENERGY_CLOSURE = 5e-3

"""
    convergence(res) -> Dict

Last-rotation convergence measures of both bodies and the verdict (`converged`).
"""
function convergence(res)
    d = Dict{String,Any}()
    ok = true
    for b in (:primary, :secondary)
        ft = force_transient(res, b)
        eb = cycle_energy_budget(res, b)
        f = isempty(ft) ? nothing : ft[end]  # needs ≥ 3 full rotations (null in JSON otherwise)
        ok &= f !== nothing && f < TOL_FORCE_TRANSIENT && abs(eb.closure[end]) < TOL_ENERGY_CLOSURE
        d[String(b)] = Dict("force_transient" => f, "energy_ratio" => eb.ratio[end],
                            "heat_storage" => eb.storage[end], "energy_closure" => eb.closure[end])
    end
    d["converged"] = ok
    d["tolerances"] = Dict("force_transient" => TOL_FORCE_TRANSIENT, "energy_closure" => TOL_ENERGY_CLOSURE)
    d["definition"] = "last full secondary rotation; force_transient = |F_c - 2F_{c-1} + F_{c-2}| / |F_c| of " *
                      "the rotation-mean inertial force; energy_ratio = E_emit/E_abs; heat_storage = dU/E_abs; " *
                      "energy_closure = (E_abs - E_emit - dU)/E_abs"
    return d
end

"Mean of the inertial vectors `R * v` over the last full secondary rotation (k samples, no duplicate end point)."
function last_cycle_mean(vs, Rs, P₂, Δt)
    k = round(Int, P₂ / Δt)
    idx = (length(vs) - k + 1):length(vs)
    return mean(Rs[i] * vs[i] for i in idx)
end

"""
    rtn_relative_acceleration(res) -> (aR, aT, aN, a_rel, r_rel, v_rel)

Thermal acceleration of the secondary relative to the primary, `F₂/m₂ − F₁/m₁` (inertial), in
the mutual-orbit RTN frame (R from the primary to the secondary, N along the orbital angular
momentum). Its orbit-averaged along-track part drives the binary YORP (BYORP) drift
`da/dt ≈ 2 ⟨a_T⟩ / n`.
"""
function rtn_relative_acceleration(res)
    e, R = res.ephem, res.rec
    m1, m2 = res.mass.primary[1], res.mass.secondary[1]
    n = length(res.times)
    a_rel = [e.R_s2i[i] * R[:secondary].force[i] / m2 - e.R_p2i[i] * R[:primary].force[i] / m1 for i in 1:n]
    r_i = [e.R_p2i[i] * e.r_sec[i] for i in 1:n]
    # velocity from central differences of the inertial relative position
    v_i = similar(r_i)
    for i in 1:n
        a, b = max(i - 1, 1), min(i + 1, n)
        v_i[i] = (r_i[b] - r_i[a]) / (res.times[b] - res.times[a])
    end
    aR = zeros(n); aT = zeros(n); aN = zeros(n)
    for i in 1:n
        R̂ = normalize(r_i[i]); N̂ = normalize(cross(r_i[i], v_i[i])); T̂ = cross(N̂, R̂)
        aR[i], aT[i], aN[i] = dot(a_rel[i], R̂), dot(a_rel[i], T̂), dot(a_rel[i], N̂)
    end
    return (aR = aR, aT = aT, aN = aN, a_rel = a_rel, r_rel = r_i, v_rel = v_i)
end

# ╔═══════════════════════════════════════════════════════════════════╗
# ║                 Thermal infrared on a spacecraft                  ║
# ╚═══════════════════════════════════════════════════════════════════╝

"""
    ir_exitance!(dest, st) -> dest

Thermal-infrared exitance of every face of one body [W/m²]: the emission `ε σ T⁴` plus the
infrared the face reflects, `R_ir F_rad` (`F_rad`: infrared received from other faces and from
the other body). These are the infrared terms of the emittance the package uses for the recoil;
the scattered sunlight `R_vis (F_sun + F_scat)` is left out.
"""
function ir_exitance!(dest, st)
    tp = st.problem.thermo_params
    pick(v, i) = length(v) == 1 ? v[1] : v[i]
    @inbounds for j in eachindex(dest)
        T = st.temperature[begin, j]
        dest[j] = pick(tp.emissivity, j) * σ_SB * T^4 + pick(tp.reflectance_ir, j) * st.flux_rad[j]
    end
    return dest
end

"""
    ir_irradiance(p, shape, M) -> SVector{3}

Thermal-infrared irradiance vector [W/m²] at the point `p` [m] in the body-fixed frame of
`shape`. Each face is a small Lambertian emitter of exitance `M[j]`, counted when it faces `p`:

    E = Σⱼ Mⱼ Aⱼ cos θⱼ / (π ρⱼ²) ŝⱼ,   ŝⱼ = (p − cⱼ) / ρⱼ,   cos θⱼ = n̂ⱼ · ŝⱼ > 0.

`E` points along the propagation of the radiation, away from the body; an absorbing surface
facing the body feels the pressure |E| / c. Faces hidden from `p` by other faces are counted too,
which is exact for a convex body. Valid for `p` many face sizes away from the surface.
"""
function ir_irradiance(p, shape, M)
    E = zero(SVector{3,Float64})
    @inbounds for j in eachindex(M)
        d = p - shape.face_centers[j]
        c = dot(shape.face_normals[j], d)
        c > 0 || continue
        ρ² = dot(d, d)
        E += (Float64(M[j]) * shape.face_areas[j] * c / (π * ρ² * ρ²)) * d
    end
    return E
end

"""
    infrared_reference(res) -> NamedTuple or nothing

Infrared irradiance [W/m²] of each body at the reference spacecraft positions of the product
window (`[spacecraft]`, inertial frame), the solar irradiance there and the distances [m] to the
two body centres. `nothing` without a reference trajectory.
"""
function infrared_reference(res)
    sc = res.spacecraft
    sc === nothing && return nothing
    e, win = res.ephem, res.i_start:res.i_end
    E = Dict(b => Vector{SVector{3,Float64}}(undef, length(win)) for b in (:primary, :secondary))
    dist = Dict(b => zeros(length(win)) for b in (:primary, :secondary))
    F_sun = zeros(length(win))
    for (k, i) in enumerate(win)
        P = sc.position[k]
        for (b, R, r) in ((:primary, e.R_p2i[i], zero(SVector{3,Float64})),
                          (:secondary, e.R_s2i[i], e.R_p2i[i] * e.r_sec[i]))
            E[b][k] = R * ir_irradiance(R' * (P - r), res.shapes[b], view(res.rec[b].M_ir, :, k))
            dist[b][k] = norm(P - r)
        end
        F_sun[k] = SOLAR_CONST / (norm(e.R_p2i[i] * e.r_sun[i] - P) / AU_M)^2
    end
    return (E = E, solar_irradiance = F_sun, distance = dist)
end

"""
Thermal-infrared export for the radiation pressure of the two bodies on a spacecraft: the
exitance of every face over the product window (one raw little-endian float32 file per body,
row-major `(epoch, face)`), the face geometry in the body-fixed frames, the body centres and
attitudes at every epoch, and the irradiance along the reference trajectory when the run has one.
Read it with `scb/infrared.py`.
"""
function write_infrared(res, out, ir)
    cfg, e = res.cfg, res.ephem
    win = res.i_start:res.i_end
    fi = cfg["frames"]["inertial"]
    pname = cfg["primary"]["spice_name"]
    rows(vs) = [collect(v) for v in vs]
    bodies = Dict{String,Any}()
    for b in (:primary, :secondary)
        c, s, M = cfg[String(b)], res.shapes[b], res.rec[b].M_ir
        file = "scb_infrared_$(lowercase(c["spice_name"])).f32"
        atomic_write(io -> write(io, htol.(M)), joinpath(out, file))  # column-major (face, epoch)
        rot = b == :primary ? e.R_p2i : e.R_s2i
        centre = b == :primary ? [zero(SVector{3,Float64}) for _ in win] : [e.R_p2i[i] * e.r_sec[i] for i in win]
        m, src = res.mass[b]
        bodies[c["spice_name"]] = Dict(
            "naif_id" => c["naif_id"],
            "body_fixed_frame" => cfg["frames"][String(b)],
            "mass" => Dict("value" => m, "units" => "kg", "source" => src),
            "shape_model" => basename(c["shape"]),
            "n_faces" => length(s.faces),
            "faces" => Dict("frame" => cfg["frames"][String(b)], "units" => "m",
                            "centers" => rows(s.face_centers), "normals" => rows(s.face_normals),
                            "areas" => Dict("units" => "m^2", "values" => s.face_areas)),
            "exitance" => Dict("file" => file, "dtype" => "float32", "byte_order" => "little",
                               "shape" => [length(win), length(s.faces)], "layout" => "row-major (epoch, face)",
                               "units" => "W/m^2",
                               "definition" => "thermal-infrared exitance eps*sigma*T^4 + R_ir*F_rad of each face; Lambertian"),
            "center" => Dict("frame" => fi, "units" => "m", "relative_to" => pname, "values" => rows(centre)),
            "rotation_to_inertial" => Dict("from" => cfg["frames"][String(b)], "to" => fi,
                                           "layout" => "3x3 matrices as rows: v_inertial = R v_body_fixed",
                                           "values" => [[collect(rot[i][k, :]) for k in 1:3] for i in win]),
            "emitted_power" => Dict("units" => "W", "definition" => "sum of exitance x area",
                                    "values" => [sum(Float64.(view(M, :, k)) .* s.face_areas) for k in 1:length(win)]),
        )
    end
    doc = Dict(
        "format" => "didymos-tpm-infrared",
        "format_version" => 1,
        "metadata" => Dict(
            "description" => "Thermal-infrared emission of Didymos and Dimorphos from a binary thermophysical " *
                             "model, for the radiation pressure on a spacecraft in Scarabaeus (SCB).",
            "generated_utc" => string(Dates.now(Dates.UTC)),
            "tpm" => "AsteroidThermoPhysicalModels.jl v0.3.1 ($(cfg["model"]["solver"]))",
            "model_flags" => cfg["model"],
            "config" => basename(cfg["_config_path"]),
            "kernels" => cfg["kernels"]["files"],
            "field" => "E = sum_j M_j A_j cos(theta_j) / (pi rho_j^2) s_j over faces facing the point; " *
                       "no occlusion between faces or by the other body",
            "interpolation" => "exitance and centres linear in time, attitudes by constant-rate rotation " *
                               "between epochs; no extrapolation",
            "time_step" => Dict("value" => res.Δt, "units" => "s"),
        ),
        "epochs" => Dict("system" => "TDB", "units" => "s", "reference" => "J2000",
                         "values" => res.times[win],
                         "utc_start" => SPICE_et2utc_safe(res, first(win)),
                         "utc_end" => SPICE_et2utc_safe(res, last(win))),
        "frame" => fi,
        "bodies" => bodies,
    )
    if ir !== nothing
        sc = res.spacecraft
        doc["reference_trajectory"] = Dict(
            "spacecraft" => sc.name, "naif_id" => sc.naif_id, "kernels" => sc.kernels,
            "position" => Dict("frame" => fi, "units" => "m", "relative_to" => pname, "values" => rows(sc.position)),
            "irradiance" => Dict("frame" => fi, "units" => "W/m^2",
                                 "values" => Dict(cfg[String(b)]["spice_name"] => rows(ir.E[b]) for b in (:primary, :secondary))),
            "solar_irradiance" => Dict("units" => "W/m^2", "values" => ir.solar_irradiance),
        )
    end
    write_json(joinpath(out, "scb_infrared.json"), doc)
end

"Summary of the infrared along the reference trajectory (for `run_summary.json`)."
function infrared_summary(res, ir)
    win = res.i_start:res.i_end
    check = maximum(abs(sum(Float64.(view(res.rec[b].M_ir, :, k)) .* res.shapes[b].face_areas) /
                        res.rec[b].emitted[i] - 1) for b in (:primary, :secondary) for (k, i) in enumerate(win))
    doc = Dict{String,Any}("exitance_vs_emitted_power_max_rel_diff" => check)
    ir === nothing && return doc
    stats(v) = Dict("min" => minimum(v), "mean" => mean(v), "max" => maximum(v))
    name(b) = res.cfg[String(b)]["spice_name"]
    total = [norm(ir.E[:primary][k] + ir.E[:secondary][k]) for k in eachindex(ir.solar_irradiance)]
    c₀ = 299_792_458.0
    merge!(doc, Dict(
        "spacecraft" => res.spacecraft.name,
        "distance_m" => Dict(name(b) => stats(ir.distance[b]) for b in (:primary, :secondary)),
        "irradiance_W_m2" => merge(Dict(name(b) => stats(norm.(ir.E[b])) for b in (:primary, :secondary)),
                                   Dict("total" => stats(total))),
        "ratio_to_solar_irradiance" => stats(total ./ ir.solar_irradiance),
        "acceleration_per_area_to_mass" => merge(stats(total ./ c₀),
            Dict("units" => "(m/s^2) / (m^2/kg)",
                 "definition" => "|E_total| / c: the acceleration of an absorbing cannonball per unit area-to-mass ratio"))))
    return doc
end

# ╔═══════════════════════════════════════════════════════════════════╗
# ║                            Outputs                                ║
# ╚═══════════════════════════════════════════════════════════════════╝

"Write through `path.part` then rename: one complete file or none (OneDrive-safe)."
function atomic_write(f, path)
    mkpath(dirname(path))
    tmp = path * ".part"
    open(f, tmp, "w")
    mv(tmp, path; force=true)
    return path
end

fmt(x::Real) = string(Float64(x))

function write_csv(path, header::Vector{String}, cols::Vector{<:AbstractVector})
    atomic_write(path) do io
        println(io, join(header, ","))
        for i in eachindex(cols[1])
            println(io, join((fmt(c[i]) for c in cols), ","))
        end
    end
end

comp(vs, k) = [v[k] for v in vs]

"""
    write_outputs(res)

Write, under `output.dir` of the configuration:

- `primary/`, `secondary/` : `diagnostics.csv` (time [s TDB], absorbed/emitted power [W], heat
  content of the conducting layer [J] from an arbitrary zero; every step),
  `thermal_force_torque.csv` (body-fixed and inertial force [N] and torque [N m] about the
  body-fixed origin and about the volume centroid, every step),
  `surface_temperature.csv` and `subsurface_temperature.csv` (last secondary rotation)
- `system/relative_acceleration_rtn.csv` : every step; `r_rel_*` primary→secondary position in the
  inertial frame [m]; `a_R, a_T, a_N` thermal acceleration of the secondary relative to the primary
  in the mutual-orbit RTN frame [m/s²]; `sun_dir_*` / `sun_dir_sec_*` unit Sun direction in the
  primary / secondary body-fixed frame [-]; `sun_distance` primary–Sun distance [m]
- `propagation_inputs.json` : the generic force/torque export (schema in README), product window
- `scb_thermal_recoil.json` : the Scarabaeus (SCB) file, product window (see `scb/thermal_recoil.py`)
- `scb_infrared.json` and `scb_infrared_<body>.f32` : the thermal-infrared emission of the two
  bodies, product window, for the radiation pressure on a spacecraft (see `write_infrared`,
  `scb/infrared.py`)
- `run_summary.json` : configuration, kernels, periods, grid, convergence, cycle means, infrared
  along the reference trajectory
"""
function write_outputs(res)
    cfg = res.cfg
    out = rootpath(cfg["output"]["dir"])
    e = res.ephem
    fi = cfg["frames"]["inertial"]
    rot = Dict(:primary => e.R_p2i, :secondary => e.R_s2i)

    for b in (:primary, :secondary)
        R = res.rec[b]
        d = joinpath(out, String(b))
        write_csv(joinpath(d, "diagnostics.csv"), ["time", "absorbed_power", "emitted_power", "heat_content"],
                  [res.times, R.absorbed, R.emitted, R.heat])
        Fi = [rot[b][i] * R.force[i] for i in eachindex(R.force)]
        Ti = [rot[b][i] * R.torque[i] for i in eachindex(R.torque)]
        Tc = centroid_torque(R.torque, R.force, res.centroid[b])
        Tci = [rot[b][i] * Tc[i] for i in eachindex(Tc)]
        write_csv(joinpath(d, "thermal_force_torque.csv"),
                  ["time", "force_x", "force_y", "force_z", "torque_x", "torque_y", "torque_z",
                   "force_inertial_x", "force_inertial_y", "force_inertial_z",
                   "torque_inertial_x", "torque_inertial_y", "torque_inertial_z",
                   "torque_centroid_x", "torque_centroid_y", "torque_centroid_z",
                   "torque_centroid_inertial_x", "torque_centroid_inertial_y", "torque_centroid_inertial_z"],
                  [res.times, comp(R.force, 1), comp(R.force, 2), comp(R.force, 3),
                   comp(R.torque, 1), comp(R.torque, 2), comp(R.torque, 3),
                   comp(Fi, 1), comp(Fi, 2), comp(Fi, 3), comp(Ti, 1), comp(Ti, 2), comp(Ti, 3),
                   comp(Tc, 1), comp(Tc, 2), comp(Tc, 3), comp(Tci, 1), comp(Tci, 2), comp(Tci, 3)])
        tT = res.times[res.save_T]
        write_csv(joinpath(d, "surface_temperature.csv"),
                  vcat(["time"], ["face_$i" for i in 1:size(R.T_surf, 1)]),
                  vcat([tT], [R.T_surf[i, :] for i in 1:size(R.T_surf, 1)]))
        depth = res.grid.Δz * collect(0:res.grid.n_depth-1)
        fs = sort(collect(keys(R.T_sub)))
        nz, nt = res.grid.n_depth, length(tT)
        write_csv(joinpath(d, "subsurface_temperature.csv"),
                  vcat(["time", "depth"], ["face_$f" for f in fs]),
                  vcat([repeat(tT; inner=nz), repeat(depth; outer=nt)], [vec(R.T_sub[f]) for f in fs]))
    end

    # System geometry and the relative thermal acceleration in the mutual-orbit RTN frame
    rtn = rtn_relative_acceleration(res)
    sun1 = [normalize(v) for v in e.r_sun]
    sun2 = [normalize(e.R_p2s[i] * (e.r_sun[i] - e.r_sec[i])) for i in eachindex(e.r_sun)]
    write_csv(joinpath(out, "system", "relative_acceleration_rtn.csv"),
              ["time", "r_rel_x", "r_rel_y", "r_rel_z", "a_R", "a_T", "a_N",
               "sun_dir_x", "sun_dir_y", "sun_dir_z", "sun_dir_sec_x", "sun_dir_sec_y", "sun_dir_sec_z",
               "sun_distance"],
              [res.times, comp(rtn.r_rel, 1), comp(rtn.r_rel, 2), comp(rtn.r_rel, 3),
               rtn.aR, rtn.aT, rtn.aN, comp(sun1, 1), comp(sun1, 2), comp(sun1, 3),
               comp(sun2, 1), comp(sun2, 2), comp(sun2, 3), norm.(e.r_sun)])

    win = res.i_start:res.i_end
    write_propagation_inputs(res, joinpath(out, "propagation_inputs.json"), win)
    write_scb(res, joinpath(out, "scb_thermal_recoil.json"), win)
    ir = infrared_reference(res)
    write_infrared(res, out, ir)
    write_summary(res, joinpath(out, "run_summary.json"); ir=ir)
    @info "Outputs written to $out"
end

xyz(vs) = Dict("x" => comp(vs, 1), "y" => comp(vs, 2), "z" => comp(vs, 3))

thermal_dict(tp) = Dict(
    "conductivity_W_m_K" => tp.conductivity[1], "density_kg_m3" => tp.density[1],
    "heat_capacity_J_kg_K" => tp.heat_capacity[1], "reflectance_vis" => tp.reflectance_vis[1],
    "reflectance_ir" => tp.reflectance_ir[1], "emissivity" => tp.emissivity[1],
    "thermal_inertia_tiu" => thermal_inertia(tp.conductivity[1], tp.density[1], tp.heat_capacity[1]))

function write_json(path, doc)
    atomic_write(path) do io
        JSON.json(io, doc; pretty=1, inline_limit=4)
    end
end

"Generic export (the schema the README documents), restricted to the product window."
function write_propagation_inputs(res, path, win)
    cfg, e = res.cfg, res.ephem
    rot = Dict(:primary => e.R_p2i, :secondary => e.R_s2i)
    block(b, name) = begin
        R = res.rec[b]
        Dict("name" => name,
             "force_bodyfixed_N" => xyz(R.force[win]),
             "torque_bodyfixed_Nm" => xyz(R.torque[win]),
             "force_inertial_N" => xyz([rot[b][i] * R.force[i] for i in win]),
             "torque_inertial_Nm" => xyz([rot[b][i] * R.torque[i] for i in win]),
             "torque_centroid_bodyfixed_Nm" => xyz(centroid_torque(R.torque[win], R.force[win], res.centroid[b])),
             "torque_centroid_inertial_Nm" => xyz([rot[b][i] * (R.torque[i] - cross(res.centroid[b], R.force[i])) for i in win]),
             "volume_centroid_bodyfixed_m" => collect(res.centroid[b]),
             "E_in_W" => R.absorbed[win], "E_out_W" => R.emitted[win])
    end
    doc = Dict(
        "metadata" => Dict(
            "description" => "Thermal recoil force and torque time series from a binary TPM of " *
                             "Didymos-Dimorphos, for orbit/attitude propagation.",
            "generated_utc" => string(Dates.now(Dates.UTC)),
            "model" => "AsteroidThermoPhysicalModels.jl v0.3.1, binary TPM ($(cfg["model"]["solver"]))",
            "epoch_start_utc" => cfg["run"]["start_utc"],
            "frames" => Dict("primary" => cfg["frames"]["primary"], "secondary" => cfg["frames"]["secondary"],
                             "inertial" => cfg["frames"]["inertial"]),
            "units" => Dict("time" => "s (TDB, past J2000)", "force" => "N", "torque" => "N*m",
                            "energy" => "W", "temperature" => "K"),
            "rotation_period_s" => Dict("primary" => res.P₁, "secondary" => res.P₂),
            "time_step_s" => res.Δt,
            "n_steps" => length(win),
            "thermal_parameters" => Dict("primary" => thermal_dict(res.thermo.primary),
                                         "secondary" => thermal_dict(res.thermo.secondary)),
            "notes" => "force/torque_bodyfixed are in each body's body-fixed frame; *_inertial are the " *
                       "same vectors rotated to the inertial frame at each epoch. torque_* is about the " *
                       "body-fixed origin, torque_centroid_* about the volume centroid of the shape " *
                       "(centre of mass for a uniform density). Divide force by body mass to obtain acceleration."),
        "time_s" => res.times[win],
        "primary" => block(:primary, cfg["primary"]["spice_name"]),
        "secondary" => block(:secondary, cfg["secondary"]["spice_name"]),
    )
    write_json(path, doc)
end

"""
Scarabaeus (SCB) export: explicit `frame` and `units` on every quantity, epochs in TDB seconds
past J2000, vectors as [x, y, z] rows. Read it with `scb/thermal_recoil.py`.
"""
function write_scb(res, path, win)
    cfg, e = res.cfg, res.ephem
    rot = Dict(:primary => e.R_p2i, :secondary => e.R_s2i)
    fi = cfg["frames"]["inertial"]
    rows(vs) = [collect(v) for v in vs]
    function body(b)
        c = cfg[String(b)]
        R = res.rec[b]
        m, src = res.mass[b]
        Dict(
            "spice_name" => c["spice_name"],
            "naif_id" => c["naif_id"],
            "body_fixed_frame" => cfg["frames"][String(b)],
            "mass" => Dict("value" => m, "units" => "kg", "source" => src),
            "shape_model" => basename(c["shape"]),
            "n_faces" => length(res.shapes[b].faces),
            "force" => Dict("frame" => fi, "units" => "N", "values" => rows(rot[b][i] * R.force[i] for i in win)),
            "torque" => Dict("frame" => fi, "units" => "N*m", "about" => "body-fixed origin",
                             "values" => rows(rot[b][i] * R.torque[i] for i in win)),
            "force_body_fixed" => Dict("frame" => cfg["frames"][String(b)], "units" => "N",
                                       "values" => rows(R.force[win])),
            "torque_body_fixed" => Dict("frame" => cfg["frames"][String(b)], "units" => "N*m",
                                        "about" => "body-fixed origin", "values" => rows(R.torque[win])),
            "volume_centroid" => Dict("frame" => cfg["frames"][String(b)], "units" => "m",
                                      "value" => collect(res.centroid[b]),
                                      "definition" => "volume centroid of the shape model (centre of mass for a uniform density)"),
            "torque_about_centroid" => Dict("frame" => fi, "units" => "N*m", "about" => "volume centroid",
                                            "values" => rows(rot[b][i] * (R.torque[i] - cross(res.centroid[b], R.force[i])) for i in win)),
            "torque_about_centroid_body_fixed" => Dict("frame" => cfg["frames"][String(b)], "units" => "N*m",
                                                       "about" => "volume centroid",
                                                       "values" => rows(centroid_torque(R.torque[win], R.force[win], res.centroid[b]))),
            "absorbed_power" => Dict("units" => "W", "values" => R.absorbed[win]),
            "emitted_power" => Dict("units" => "W", "values" => R.emitted[win]),
        )
    end
    doc = Dict(
        "format" => "didymos-tpm-scb",
        "format_version" => 1,
        "metadata" => Dict(
            "description" => "Thermal recoil force and torque on Didymos and Dimorphos from a binary " *
                             "thermophysical model, for Scarabaeus (SCB) propagation of the Hera system.",
            "generated_utc" => string(Dates.now(Dates.UTC)),
            "tpm" => "AsteroidThermoPhysicalModels.jl v0.3.1 ($(cfg["model"]["solver"]))",
            "model_flags" => cfg["model"],
            "config" => basename(cfg["_config_path"]),
            "kernels" => cfg["kernels"]["files"],
            "interpolation" => "linear between samples; no extrapolation outside the epochs",
            "rotation_period" => Dict("primary" => res.P₁, "secondary" => res.P₂, "units" => "s"),
            "time_step" => Dict("value" => res.Δt, "units" => "s"),
            "convergence" => convergence(res),
        ),
        "epochs" => Dict("system" => "TDB", "units" => "s", "reference" => "J2000",
                         "values" => res.times[win],
                         "utc_start" => SPICE_et2utc_safe(res, first(win)),
                         "utc_end" => SPICE_et2utc_safe(res, last(win))),
        "bodies" => Dict(cfg["primary"]["spice_name"] => body(:primary),
                         cfg["secondary"]["spice_name"] => body(:secondary)),
    )
    write_json(path, doc)
end

# UTC strings need the leapseconds kernel; reload it on demand (the pool is cleared after the geometry)
function SPICE_et2utc_safe(res, i)
    lsk = filter(p -> endswith(p, ".tls"), kernel_paths(res.cfg))
    isempty(lsk) && return ""
    SPICE.furnsh(first(lsk))
    s = SPICE.et2utc(res.times[i], :ISOC, 3)
    SPICE.unload(first(lsk))
    return s
end

function write_summary(res, path; ir=infrared_reference(res))
    cfg = res.cfg
    e = res.ephem
    rtn = rtn_relative_acceleration(res)
    k = round(Int, res.P₂ / res.Δt)
    lastcyc = (length(res.times) - k + 1):length(res.times)
    n_mean = 2π / res.P₂
    a_sep = mean(norm.(rtn.r_rel[lastcyc]))
    aT = mean(rtn.aT[lastcyc])
    shape_info(b) = Dict("file" => cfg[String(b)]["shape"], "n_faces" => length(res.shapes[b].faces),
                         "volume_m3" => polyhedron_volume(res.shapes[b]),
                         "equivalent_radius_m" => equivalent_radius(res.shapes[b]),
                         "volume_centroid_m" => collect(res.centroid[b]),
                         "volume_centroid_offset_m" => norm(res.centroid[b]))
    Tc(b) = centroid_torque(res.rec[b].torque, res.rec[b].force, res.centroid[b])
    cyc_mean(b, vs, Rs) = collect(last_cycle_mean(vs, Rs, res.P₂, res.Δt))
    doc = Dict(
        "config" => filter(kv -> !startswith(first(kv), "_"), cfg),
        "run_window_utc" => collect(res.run_window_utc),
        "product_window" => Dict("i_start" => res.i_start, "i_end" => res.i_end,
                                 "et_start" => res.times[res.i_start], "et_end" => res.times[res.i_end]),
        "time_step_s" => res.Δt,
        "n_steps" => length(res.times),
        "rotation_period_s" => Dict("primary" => res.P₁, "secondary" => res.P₂),
        "heliocentric_distance_au" => res.r_helio_au,
        "temperature_window" => Dict("i_start" => first(res.save_T), "i_end" => last(res.save_T)),
        "deep_reset_rotations_applied" => res.n_reset,
        "subsurface_faces" => Dict("primary" => res.faces.primary, "secondary" => res.faces.secondary),
        "depth_step_m" => res.grid.Δz,
        "skin_depth_m" => Dict(
            "definition" => "sqrt(4 pi P k / (rho Cp)) (package convention); e-folding depth = this / (2 pi)",
            "primary" => thermal_skin_depth(res.P₁, res.thermo.primary.conductivity[1],
                                            res.thermo.primary.density[1], res.thermo.primary.heat_capacity[1]),
            "secondary" => thermal_skin_depth(res.P₂, res.thermo.secondary.conductivity[1],
                                              res.thermo.secondary.density[1], res.thermo.secondary.heat_capacity[1])),
        "shapes" => Dict("primary" => shape_info(:primary), "secondary" => shape_info(:secondary)),
        "mass_kg" => Dict("primary" => res.mass.primary[1], "secondary" => res.mass.secondary[1],
                          "source_primary" => res.mass.primary[2], "source_secondary" => res.mass.secondary[2]),
        "cycle_energy_ratio" => Dict("primary" => cycle_energy_ratio(res, :primary),
                                     "secondary" => cycle_energy_ratio(res, :secondary)),
        "cycle_energy_budget" => Dict(String(b) => Dict(String(k) => v for (k, v) in pairs(cycle_energy_budget(res, b)))
                                      for b in (:primary, :secondary)),
        "force_transient" => Dict("primary" => force_transient(res, :primary),
                                  "secondary" => force_transient(res, :secondary)),
        "convergence" => convergence(res),
        "last_cycle_mean_inertial" => Dict(
            "frame" => cfg["frames"]["inertial"],
            "force_N" => Dict("primary" => cyc_mean(:primary, res.rec[:primary].force, e.R_p2i),
                              "secondary" => cyc_mean(:secondary, res.rec[:secondary].force, e.R_s2i)),
            "torque_Nm" => Dict("primary" => cyc_mean(:primary, res.rec[:primary].torque, e.R_p2i),
                                "secondary" => cyc_mean(:secondary, res.rec[:secondary].torque, e.R_s2i)),
            "torque_about_centroid_Nm" => Dict("primary" => cyc_mean(:primary, Tc(:primary), e.R_p2i),
                                               "secondary" => cyc_mean(:secondary, Tc(:secondary), e.R_s2i))),
        "last_cycle_mean_body_fixed" => Dict(
            "force_N" => Dict("primary" => collect(mean(res.rec[:primary].force[lastcyc])),
                              "secondary" => collect(mean(res.rec[:secondary].force[lastcyc]))),
            "torque_Nm" => Dict("primary" => collect(mean(res.rec[:primary].torque[lastcyc])),
                                "secondary" => collect(mean(res.rec[:secondary].torque[lastcyc]))),
            "torque_about_centroid_Nm" => Dict("primary" => collect(mean(Tc(:primary)[lastcyc])),
                                               "secondary" => collect(mean(Tc(:secondary)[lastcyc])))),
        "relative_acceleration_rtn" => Dict(
            "definition" => "F_sec/m_sec - F_pri/m_pri in the mutual-orbit RTN frame, mean over the last secondary rotation",
            "units" => "m/s^2",
            "mean_R" => mean(rtn.aR[lastcyc]), "mean_T" => aT, "mean_N" => mean(rtn.aN[lastcyc]),
            "mean_separation_m" => a_sep,
            "byorp_da_dt_m_per_yr" => 2 * aT / n_mean * 365.25 * 86400,
            "byorp_note" => "da/dt = 2 <a_T> / n for a near-circular orbit; one cycle, scales as 1/mass"),
        "infrared_on_spacecraft" => infrared_summary(res, ir),
        "wall_time_s" => res.wall_s,
        "tpm_package" => "AsteroidThermoPhysicalModels.jl v0.3.1",
    )
    write_json(path, doc)
end

end # module
