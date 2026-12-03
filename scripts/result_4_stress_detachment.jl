# Paper Fig. 4 -- Stewart-informed open-flow reference (Da = 180; Lambda, eta,
# k_d,max/Lambda and L_c from the dimensional reconstruction in PaperCommon).
# Treated/untreated and detachment/no-detachment controls, with both solutes Robin.
# The parameters are not a calibration of the Re-dependent erosion law.
# Run from repository root:
#   julia -t 8 --project=. scripts/result_4_stress_detachment.jl
# Optional: PAPER_FIG4_T=54 for the extended observation horizon.
include(joinpath(@__DIR__, "common", "PaperCommon.jl"))

const OUT = joinpath(PAPER_OUT, "main", "fig4_stewart", run_label())
mkpath(OUT)
const TEND_CAM = PAPER_PROBE ? 12.0 : parse(Float64, get(ENV, "PAPER_FIG4_T", "30.0"))
@assert TEND_CAM > ST.tstart_campaign
const T_OBS = filter(t -> t <= TEND_CAM + 1e-8, [12.0, 18.0, 30.0, 54.0])
const RE_LIST = reynolds_grid(:open; dense=true)
const VARIANTS = (:B, :U, :C, :CU)
const HEADER = ["variant", "Re", "U_m_s", "tau_w_Pa", "Bi_C", "Bi_A", "Lambda", "kdmax", "eta",
    "Da", "T_campaign_end", "T_campaign_obs", "T_physical_hours", "G", "B_tot", "R_post", "L",
    "Phi", "Phi_tstart", "P", "K", "D", "E", "D_inert", "kd", "mass_residual",
    "thickness_residual", "phi_max", "N", "dt"]

jobs = [(Re, v) for Re in RE_LIST for v in VARIANTS]
println("fig4: ", length(jobs), " simulation cases, T_campaign=", TEND_CAM)
function fig4_case(job)
    Re, v = job
    r = stewart_sim(Re; variant=v, T_campaign=TEND_CAM, T_obs_campaign=T_OBS)
    @printf("fig4 variant=%s Re=%g tau=%.6g Pa\n", string(v), Re, r.tau)
    return [(string(v), Re, r.U, r.tau, r.Bi, r.Bi_A, r.Lambda, r.kdmax, r.eta, ST.Da,
             TEND_CAM, o.T / r.F, (o.T / r.F) * ST.hours_per_unit,
             o.G, o.B_tot, o.R_post, o.L, o.Phi, r.s.Phi_tstart,
             o.P, o.K, o.D, o.E, o.Dinert, o.kd,
             r.s.residual, r.s.L_residual, r.s.phi_max, PAPER_N, PAPER_DT_STEWART)
            for o in r.s.obs]
end
rows = run_jobs(fig4_case, jobs, joinpath(OUT, "fig4_stewart_long.csv"), HEADER)

# Pairs at identical Re and observation time; E_rel compares treated to untreated
# under identical mechanics. A reduction in B_tot alone is NOT attributable to killing.
# Budget terms over Phi_u(T): E_rel - 1 = dP + mK + dD (production, killing, detachment).
col(name) = findfirst(==(name), HEADER)
bykey = Dict((r[col("Re")], round(r[col("T_campaign_obs")]; digits=6), r[1]) => r for r in rows)
paired = Any[]
for Re in RE_LIST, T in T_OBS
    b, u = bykey[(Re,T,"B")], bykey[(Re,T,"U")]
    c, cu = bykey[(Re,T,"C")], bykey[(Re,T,"CU")]
    phu = u[col("Phi")]
    dP = (b[col("P")] - u[col("P")]) / phu
    mK = -b[col("K")] / phu
    dD = -(b[col("D")] - u[col("D")]) / phu
    push!(paired, (Re, b[col("U_m_s")], b[col("tau_w_Pa")], T, b[col("T_physical_hours")],
                   b[col("Bi_C")], b[col("Bi_A")],
                   (x[col(k)] for x in (b, u, c, cu) for k in ("G", "B_tot", "R_post"))...,
                   b[col("Phi")] / phu, c[col("Phi")] / cu[col("Phi")], dP, mK, dD, dP + mK + dD))
end
write_csv(joinpath(OUT, "fig4_stewart_paired.csv"),
    ["Re", "U_m_s", "tau_w_Pa", "T_campaign", "T_physical_hours", "Bi_C", "Bi_A",
     "G_treated", "Btot_treated", "Rpost_treated",
     "G_untreated", "Btot_untreated", "Rpost_untreated",
     "G_treated_no_detach", "Btot_treated_no_detach", "Rpost_treated_no_detach",
     "G_untreated_no_detach", "Btot_untreated_no_detach", "Rpost_untreated_no_detach",
     "Erel", "Erel_no_detach", "dP", "mK", "dD", "budget_sum"], paired)
println("Saved: ", OUT)
