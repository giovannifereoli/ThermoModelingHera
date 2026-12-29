# Run one binary TPM configuration headless.
#
#   julia --project=. scripts/run_tpm.jl config/hera_ops.toml
#
# Writes output/<name>/ (see DidymosTPM.write_outputs) and prints the convergence summary.

include(joinpath(@__DIR__, "..", "src", "DidymosTPM.jl"))
using .DidymosTPM
using Printf

length(ARGS) == 1 || error("usage: julia --project=. scripts/run_tpm.jl <config.toml>")
cfg = DidymosTPM.load_config(ARGS[1])
res = DidymosTPM.run_tpm(cfg)

row(v, f="%.4f") = join((Printf.format(Printf.Format(f), x) for x in v), "  ")
println("\nPer secondary rotation (from the start of the run):")
for b in (:primary, :secondary)
    eb = DidymosTPM.cycle_energy_budget(res, b)
    println("  $b")
    println("    E_emit / E_abs            : ", row(eb.ratio))
    println("    heat storage  dU / E_abs  : ", row(eb.storage, "%+.4f"))
    println("    energy closure            : ", row(eb.closure, "%+.1e"))
    println("    force transient           : ", row(DidymosTPM.force_transient(res, b), "%.1e"))
end
conv = DidymosTPM.convergence(res)
if conv["converged"]
    println("\nConverged: force transient < $(DidymosTPM.TOL_FORCE_TRANSIENT), |energy closure| < $(DidymosTPM.TOL_ENERGY_CLOSURE) in the last rotation.")
else
    @warn "Not converged in the last rotation (force transient ≥ $(DidymosTPM.TOL_FORCE_TRANSIENT) or " *
          "|energy closure| ≥ $(DidymosTPM.TOL_ENERGY_CLOSURE)): add spin-up rotations " *
          "(run.spinup_secondary_rotations); a large closure points to the time step instead."
end
