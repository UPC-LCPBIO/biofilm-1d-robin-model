# Proposed microfluidic-effective moving-boundary result (exploratory parameters).
# Restores the confinement feedback without altering the solver or Stewart figure.
# Both solutes use Reynolds-dependent Robin transfer, Bi_A = eta * Bi_C.
# Paired controls: treated/untreated with and without detachment. For Da=18,
# a further matched, frozen-initial-obstruction pair isolates the effect of
# growth-dependent obstruction from the initial mechanical loading.
#
# From repository root (Julia required):
#   OPENBLAS_NUM_THREADS=1 PAPER_MICRO_PILOT=1 julia -t 1 --project=. scripts/result_4_microfluidic_clogging.jl
#   OPENBLAS_NUM_THREADS=1 julia -t 1 --project=. scripts/result_4_microfluidic_clogging.jl
#   OPENBLAS_NUM_THREADS=1 PAPER_PROBE=1 julia -t 1 --project=. scripts/result_4_microfluidic_clogging.jl
#
# PAPER_PROBE=1 changes N, dt and horizon: debugging only, NOT publication data.
# PAPER_MICRO_PILOT=1 retains scientific N, dt, T but computes Da=18 at
# Re=0.1,10,100 only. No manuscript conclusions should be drawn from pilot runs.
# The default Re range (0.1...100) follows the nominal microfluidic interval
# stated in revised Methods. The old Re=300,1000 values are excluded here.
# We keep Re_ref=1000 only as the pre-existing stress-normalisation reference.
# Output schema v2: results/paper/main/fig4_micro_clogging/v2/{pilot,full,probe}/.
# This separate path deliberately prevents run_jobs from reusing cached v1 data.

include(joinpath(@__DIR__, "common", "PaperCommon.jl"))
using Printf

const PS = MICRO_PS
const ETA = 1.0                  # exploratory equal external transfer; as in revised Fig. 3
const LAMBDA = BASE.Lambda        # exploratory regime; distinct from Stewart
const A0 = BASE.A0_fig4          # exploratory fixed dose
const KDMAX = BASE.kdmax
const QEXP = BASE.q
const T_START = BASE.tstart
const T_END = PAPER_PROBE ? 12.0 : 30.0
const T_OBS = PAPER_PROBE ? [12.0] : [12.0, 18.0, 30.0]
const PILOT = get(ENV, "PAPER_MICRO_PILOT", "0") == "1" && !PAPER_PROBE
const RUN_NAME = PAPER_PROBE ? "probe" : (PILOT ? "pilot" : run_label())
const SCRIPT_VERSION = "micro-clogging-diagnostics-v2"
const OUT = joinpath(PAPER_OUT, "main", "fig4_micro_clogging", "v2", RUN_NAME)
mkpath(OUT)

const RE_GRID = PILOT ? [0.1, 10.0, 100.0] :
    limit_re(filter(x -> x <= 100.0, PS.Re_fig4))
const DA_GRID = PILOT ? [18.0] : PS.Da_values
const GH = git_hash()
const SREF = sigma_ref(PS)
const PHI_INIT = clamp(PS.chi_H * BASE.L0tilde, 0.0, PS.phi_c_max)
const AMP_INIT = (1 - PHI_INIT)^(-2)

# B: treated + dynamic clogging; U: untreated + dynamic clogging.
# C/CU: identical treated/untreated controls without surface detachment.
# F/FU: frozen initial clogging, only at Da=18; the two cases have exactly
# the same initial stress as B/U but no growth-induced change in stress.
const MAIN_VARIANTS = (:B, :U, :C, :CU)
const ABLATION_VARIANTS = (:F, :FU)

@assert 0 < ETA && 0 < PHI_INIT < 1
@assert T_START < T_END
@assert isapprox(PS.Re_ref, 1000.0)

function micro_clogging_fraction(L::Real)
    return clamp(PS.chi_H * Float64(L), 0.0, PS.phi_c_max)
end
micro_amplification(L::Real) = (1 - micro_clogging_fraction(L))^(-2)

# Physical geometric clogging continues to evolve in every run, but F/FU
# intentionally use the *initial* mechanical amplification for detachment.
# A frozen-closure run is not a geometrically frozen biofilm.
mechanical_amplification(L::Real, variant::Symbol) =
    variant in (:F, :FU) ? AMP_INIT : micro_amplification(L)

function diagnostic_kd(t::Real, L::Real, variant::Symbol, kdl, kdc)
    variant in (:C, :CU) && return 0.0
    return variant in (:F, :FU) ? kdc : kdl(Float64(t), Float64(L))
end

function detachment_setup(Re::Float64, variant::Symbol)
    if variant in (:C, :CU)
        return (nothing, 0.0)
    end
    if variant in (:F, :FU)
        # Matched instantaneous k_d at L=L(0); thereafter constant in time.
        ratio = clean_stress(Re, PS) * AMP_INIT / SREF
        k0 = KDMAX * min(1.0, max(0.0, ratio))^QEXP
        return (nothing, k0)
    end
    return (kd_callback(Re, PS; kdmax=KDMAX, q=QEXP, sref=SREF,
                        saturate=true), 0.0)
end

const HEADER = [
    "Da", "Re", "variant", "T_obs", "Bi_C", "Bi_A", "eta", "Lambda", "A0",
    "G", "B_tot", "R_post", "L", "Phi", "Phi_tstart",
    "Phi_c", "clogging_amplification", "amplification_vs_initial",
    "sigma0_Pa", "sigma_eff_Pa", "kd", "P", "K", "D", "E", "D_inert",
    "mass_residual", "thickness_residual", "phi_max", "N", "dt", "git",
    "phi_min", "clipped_biomass_total", "clipped_solute_total",
    "observation_actual_time", "script_version",
]

jobs = [(Da, Re, v) for Da in DA_GRID for Re in RE_GRID for v in MAIN_VARIANTS]
append!(jobs, [(18.0, Re, v) for Re in RE_GRID for v in ABLATION_VARIANTS if 18.0 in DA_GRID])
println("Microfluidic exploratory: ", length(jobs), " cases; Re=", RE_GRID,
        "; Da=", DA_GRID, "; eta=", ETA, "; T=", T_END,
        "; frozen-clogging ablation at Da=18")

function micro_case(job)
    Da, Re, variant = job
    Bi_C = bi_from_re(Re, PS)
    Bi_A = ETA * Bi_C
    kdl, kdc = detachment_setup(Re, variant)
    untreated = variant in (:U, :CU, :FU)
    result = simulate(; N=PAPER_N, dt=PAPER_DT_EXPLORATORY,
        Tfinal=T_END, T_obs=T_OBS, hist_every=500,
        L0tilde=BASE.L0tilde, C_init=0.0, A_init=0.0,
        Da=Da, Ktilde=PS.Ktilde, Lambda=LAMBDA, Da_a=0.0,
        beta_Ab=BASE.beta_Ab, PiE0=BASE.PiE0,
        kill_power=BASE.kill_power, gamma_kill=BASE.gamma_kill,
        live_frac0=BASE.live_frac0, Lmin=1.0e-4,
        C_top_bc=:robin, C_top_robin_Bi=Bi_C,
        A_top_bc=:robin, A_top_robin_Bi=Bi_A,
        A_step_time=T_START, A_step_value=untreated ? 0.0 : A0,
        k_d_law=kdl, k_d=kdc, m_exp=2.0, L_ref=BASE.L0tilde)

    # An inexpensive trajectory useful for interpreting the mechanism,
    # saved for a representative Re, including the fixed-clogging control.
    if Da == 18.0 && Re == 10.0 && variant in (:B, :U, :F, :FU)
        h = result.hist
        sample_rows = Any[]
        for i in eachindex(h[:t])
            ht, hL = h[:t][i], h[:L][i]
            amp_geometry = micro_amplification(hL)
            amp_used = mechanical_amplification(hL, variant)
            # Recompute the coefficient from the *recorded* state. The original
            # hist[:kd] was 0 at t=0 and otherwise lagged one time step.
            kdiagnostic = diagnostic_kd(ht, hL, variant, kdl, kdc)
            entry = (ht, hL, h[:Phi][i], micro_clogging_fraction(hL),
                     amp_used, amp_geometry, clean_stress(Re, PS) * amp_used,
                     kdiagnostic, h[:P][i], h[:K][i], h[:D][i])
            # The core integrator may record t≈Tfinal and t=Tfinal separately.
            # Retain the last record instead of making an apparent duplicate.
            if !isempty(sample_rows) && abs(ht - sample_rows[end][1]) < 0.25 * PAPER_DT_EXPLORATORY
                sample_rows[end] = entry
            else
                push!(sample_rows, entry)
            end
        end
        write_csv(joinpath(OUT, "history_Da18_Re10_$(variant).csv"),
            ["t", "L", "Phi", "Phi_c_geometric", "amp_applied", "amp_geometric",
             "sigma_eff_Pa", "kd_applied", "P", "K", "D"], sample_rows)
    end

    @printf("micro Da=%g Re=%g variant=%s, G=%.6g, Btot=%.6g, residual=%.3e\n",
            Da, Re, string(variant), result.G_final, result.B_tot, result.residual)
    s0 = clean_stress(Re, PS)
    return [(Da, Re, string(variant), o.T, Bi_C, Bi_A, ETA, LAMBDA, A0,
             o.G, o.B_tot, o.R_post, o.L, o.Phi, result.Phi_tstart,
             micro_clogging_fraction(o.L), mechanical_amplification(o.L, variant),
             mechanical_amplification(o.L, variant) / AMP_INIT,
             s0, s0 * mechanical_amplification(o.L, variant),
             diagnostic_kd(o.t_actual, o.L, variant, kdl, kdc),
             o.P, o.K, o.D, o.E, o.Dinert,
             # IMPORTANT: per-observation residuals, not the final-time
             # residual repeated under intermediate observation times.
             o.Phi - result.Phi_initial - (o.P - o.K - o.D + o.clipB),
             (o.L - BASE.L0tilde) - (o.P - o.E), result.phi_max,
             PAPER_N, PAPER_DT_EXPLORATORY, GH,
             result.phi_min, result.clipped_biomass, result.clipped_solute,
             o.t_actual, SCRIPT_VERSION)
            for o in result.obs]
end

rows = run_jobs(micro_case, jobs, joinpath(OUT, "micro_clogging_long.csv"), HEADER)
col(name) = findfirst(==(name), HEADER)
bykey = Dict((r[col("Da")], r[col("Re")], r[col("T_obs")], r[col("variant")]) => r
             for r in rows)
paired = Any[]
for Da in DA_GRID, Re in RE_GRID, T in T_OBS
    b, u = bykey[(Da, Re, T, "B")], bykey[(Da, Re, T, "U")]
    c, cu = bykey[(Da, Re, T, "C")], bykey[(Da, Re, T, "CU")]
    phu = u[col("Phi")]
    dP = (b[col("P")] - u[col("P")]) / phu
    mK = -b[col("K")] / phu
    dD = -(b[col("D")] - u[col("D")]) / phu
    Erel = b[col("Phi")] / phu
    f = Da == 18.0 ? bykey[(Da, Re, T, "F")] : nothing
    fu = Da == 18.0 ? bykey[(Da, Re, T, "FU")] : nothing
    push!(paired, (Da, Re, T, b[col("Bi_C")], b[col("Bi_A")],
        b[col("G")], u[col("G")], c[col("G")], cu[col("G")],
        b[col("B_tot")], u[col("B_tot")], c[col("B_tot")], cu[col("B_tot")],
        Erel, c[col("Phi")] / cu[col("Phi")],
        b[col("Phi_c")], b[col("clogging_amplification")],
        b[col("amplification_vs_initial")], b[col("kd")],
        dP, mK, dD, dP + mK + dD, Erel - 1 - (dP + mK + dD),
        f === nothing ? NaN : f[col("G")],
        fu === nothing ? NaN : fu[col("G")],
        f === nothing ? NaN : f[col("B_tot")],
        fu === nothing ? NaN : fu[col("B_tot")],
        f === nothing ? NaN : f[col("Phi")] / fu[col("Phi")],
        f === nothing ? NaN : b[col("G")] - f[col("G")],
        f === nothing ? NaN : b[col("B_tot")] - f[col("B_tot")]))
end
write_csv(joinpath(OUT, "micro_clogging_paired.csv"),
    ["Da", "Re", "T_obs", "Bi_C", "Bi_A",
     "G_treated", "G_untreated", "G_no_detach_treated", "G_no_detach_untreated",
     "Btot_treated", "Btot_untreated", "Btot_no_detach_treated", "Btot_no_detach_untreated",
     "Erel", "Erel_no_detach", "Phi_c_treated", "amp_treated", "amp_vs_initial",
     "kd_treated", "dP", "mK", "dD", "budget_sum", "budget_residual",
     "G_frozen_treated_Da18", "G_frozen_untreated_Da18",
     "Btot_frozen_treated_Da18", "Btot_frozen_untreated_Da18",
     "Erel_frozen_Da18", "deltaG_dynamic_minus_frozen_Da18",
     "deltaBtot_dynamic_minus_frozen_Da18"], paired)

println("Microfluidic exploratory outputs saved in: ", OUT)
println("WARNING: no physical microfluidic-channel calibration is claimed.")
