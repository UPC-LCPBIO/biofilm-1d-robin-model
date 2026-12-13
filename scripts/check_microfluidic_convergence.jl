# RSIF microfluidic clogging -- fixed-physics convergence screen.
# Identical physical parameters to scripts/result_4_microfluidic_clogging.jl.
# First run: B and F only (dynamic vs frozen mechanical closure); 8 cases.
# Optional PAPER_CONV_ALL=1 adds U and FU, reusing cached B and F; 16 cases total.
#
# From the repository root, with other workloads running:
# OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 julia -t 1 --project=. scripts/check_microfluidic_convergence.jl
# OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PAPER_CONV_ALL=1 julia -t 1 --project=. scripts/check_microfluidic_convergence.jl
#
# No solver, Stewart or manuscript changes. Only the numerical discretisation
# changes. Outputs: results/paper/verification/micro_clogging_convergence_v1/.

include(joinpath(@__DIR__, "common", "PaperCommon.jl"))
using Printf

@assert !PAPER_PROBE "Do not enable PAPER_PROBE for scientific convergence."
const PS = MICRO_PS
const DA = 18.0
const RE = 100.0
const T_END = 30.0
const ETA = 1.0
const A0 = BASE.A0_fig4
const KDMAX = BASE.kdmax
const QEXP = BASE.q
const SREF = sigma_ref(PS)
const PHI_INIT = clamp(PS.chi_H * BASE.L0tilde, 0.0, PS.phi_c_max)
const AMP_INIT = (1 - PHI_INIT)^(-2)
const BI_C = bi_from_re(RE, PS)
const BI_A = ETA * BI_C
const OUT = joinpath(PAPER_OUT, "verification", "micro_clogging_convergence_v1")
mkpath(OUT)

# Spatial: N = 160, 320, 640 at fixed dt. Time: dt halved at fixed N.
# Keeping the baseline in this list independently checks the pilot's values.
const SETTINGS = [(160, 2.0e-4), (320, 2.0e-4),
                  (640, 2.0e-4), (320, 1.0e-4)]
const ALL_VARIANTS = get(ENV, "PAPER_CONV_ALL", "0") == "1"
const VARIANTS = ALL_VARIANTS ? (:B, :F, :U, :FU) : (:B, :F)
const GH = git_hash()

# B/U use the instantaneous microfluidic load; F/FU hold the load fixed
# at its initial value, while geometry and transport evolve normally.
function detachment_settings(v::Symbol)
    ratio0 = clean_stress(RE, PS) * AMP_INIT / SREF
    kd_initial = KDMAX * min(1.0, max(0.0, ratio0))^QEXP
    if v in (:F, :FU)
        return nothing, kd_initial
    end
    return kd_callback(RE, PS; kdmax=KDMAX, q=QEXP, sref=SREF,
                       saturate=true), 0.0
end

const HEADER = [
    "N", "dt", "variant", "Da", "Re", "T_obs", "t_actual",
    "Bi_C", "Bi_A", "G", "B_tot", "Phi", "L", "Phi_c",
    "kd_end", "P", "K", "D", "mass_residual", "thickness_residual",
    "phi_min", "phi_max", "clip_biomass", "clip_solute", "git",
]

function run_one(job)
    N, dt, v = job
    kd_law, kd_const = detachment_settings(v)
    untreated = v in (:U, :FU)
    result = simulate(; N=N, dt=dt, Tfinal=T_END, T_obs=[T_END],
        hist_every=typemax(Int),
        L0tilde=BASE.L0tilde, C_init=0.0, A_init=0.0,
        Da=DA, Ktilde=PS.Ktilde, Lambda=BASE.Lambda, Da_a=0.0,
        beta_Ab=BASE.beta_Ab, PiE0=BASE.PiE0,
        kill_power=BASE.kill_power, gamma_kill=BASE.gamma_kill,
        live_frac0=BASE.live_frac0, Lmin=1.0e-4,
        C_top_bc=:robin, C_top_robin_Bi=BI_C,
        A_top_bc=:robin, A_top_robin_Bi=BI_A,
        A_step_time=BASE.tstart, A_step_value=untreated ? 0.0 : A0,
        k_d_law=kd_law, k_d=kd_const, m_exp=2.0,
        L_ref=BASE.L0tilde)
    @assert length(result.obs) == 1 "Expected exactly one observation at T=30."
    o = only(result.obs)
    kd_end = kd_law === nothing ? kd_const : kd_law(o.t_actual, o.L)
    # Compute residuals at the observation time, rather than copying the
    # final-time diagnostics to earlier observation rows.
    resid_mass = o.Phi - result.Phi_initial - (o.P - o.K - o.D + o.clipB)
    resid_L = o.L - BASE.L0tilde - (o.P - o.E)
    @printf("N=%d dt=%.1e variant=%s: Btot=%.9f G=%.9f kd=%.5g resid=%.2e\n",
            N, dt, string(v), o.B_tot, o.G, kd_end, resid_mass)
    return [(N, dt, string(v), DA, RE, o.T, o.t_actual,
        BI_C, BI_A, o.G, o.B_tot, o.Phi, o.L,
        clamp(PS.chi_H * o.L, 0.0, PS.phi_c_max),
        kd_end, o.P, o.K, o.D, resid_mass, resid_L,
        result.phi_min, result.phi_max, result.clipped_biomass,
        result.clipped_solute, GH)]
end

jobs = [(N, dt, v) for (N, dt) in SETTINGS for v in VARIANTS]
println("Microfluidic convergence: Da=", DA, ", Re=", RE,
        ", variants=", VARIANTS, ", settings=", SETTINGS)
println("No physical parameters are varied; 1 Julia thread recommended.")
rows = run_jobs(run_one, jobs, joinpath(OUT, "convergence_raw.csv"), HEADER)

col(name) = findfirst(==(name), HEADER)
getrow(N, dt, v) = only(r for r in rows if r[col("N")] == N &&
                    isapprox(r[col("dt")], dt; rtol=0.0, atol=1e-12) &&
                    r[col("variant")] == v)

pairs = Any[]
for (N, dt) in SETTINGS
    b, f = getrow(N, dt, "B"), getrow(N, dt, "F")
    # Absolute differences between the fully dynamic and frozen-closure runs.
    # IMPORTANT: these are *small*, so convergence must be assessed for the
    # difference itself, not only for individual biomass values.
    dG = b[col("G")] - f[col("G")]
    dB = b[col("B_tot")] - f[col("B_tot")]
    dPhi = b[col("Phi")] - f[col("Phi")]
    erel_b = NaN; erel_f = NaN; dErel = NaN
    if ALL_VARIANTS
        u, fu = getrow(N, dt, "U"), getrow(N, dt, "FU")
        erel_b = b[col("Phi")] / u[col("Phi")]
        erel_f = f[col("Phi")] / fu[col("Phi")]
        dErel = erel_b - erel_f
    end
    push!(pairs, (N, dt, dG, dB, dPhi, erel_b, erel_f, dErel,
        b[col("mass_residual")], f[col("mass_residual")],
        b[col("thickness_residual")], f[col("thickness_residual")],
        b[col("phi_min")], f[col("phi_min")],
        b[col("clip_biomass")], f[col("clip_biomass")],
        b[col("clip_solute")], f[col("clip_solute")]))
end

PAIR_HEADER = ["N", "dt", "delta_G_dynamic_minus_frozen",
    "delta_Btot_dynamic_minus_frozen", "delta_Phi_dynamic_minus_frozen",
    "Erel_dynamic", "Erel_frozen", "delta_Erel_dynamic_minus_frozen",
    "mass_residual_dynamic", "mass_residual_frozen",
    "thickness_residual_dynamic", "thickness_residual_frozen",
    "phi_min_dynamic", "phi_min_frozen",
    "clip_biomass_dynamic", "clip_biomass_frozen",
    "clip_solute_dynamic", "clip_solute_frozen"]
write_csv(joinpath(OUT, "convergence_pairs.csv"), PAIR_HEADER, pairs)

# Compare the *difference* to the N=320, dt=2e-4 pilot-equivalent reference.
ref = only(p for p in pairs if p[1] == 320 && p[2] == 2.0e-4)
summary_rows = Any[]
for p in pairs
    dG, dB, dPhi = p[3], p[4], p[5]
    deltaB_err = dB - ref[4]
    deltaB_err_rel = abs(deltaB_err) / max(abs(ref[4]), 1.0e-15)
    push!(summary_rows, (p[1], p[2], dB, deltaB_err,
                         deltaB_err_rel, dG, dG - ref[3],
                         dPhi, dPhi - ref[5]))
end
write_csv(joinpath(OUT, "convergence_vs_baseline.csv"),
    ["N", "dt", "delta_Btot", "change_in_delta_Btot_vs_baseline",
     "relative_change_in_delta_Btot_vs_baseline",
     "delta_G", "change_in_delta_G_vs_baseline",
     "delta_Phi", "change_in_delta_Phi_vs_baseline"], summary_rows)

@printf("\nBaseline N=320 dt=2e-4: ΔBtot(dynamic-frozen) = %.9g\n", ref[4])
for p in summary_rows
    @printf("N=%d dt=%.1e: ΔBtot=%.9g, relative change vs baseline=%.3g%%\n",
        p[1], p[2], p[3], 100 * p[5])
end
println("Output: ", OUT)
println("A small mass-balance residual does NOT by itself establish convergence.")
println("Inspect both spatial (160/320/640) and time-step (320/2e-4 vs 320/1e-4) sensitivity.")
