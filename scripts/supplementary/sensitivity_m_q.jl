# Paper SI: detachment-exponent sensitivity in the SAME
# Stewart-informed configuration as Fig. 4 (Da = 180, reconstructed Lambda, eta, Sc_C).
# m changes the L-dependence: E_m = kd(Re,L) Lref^2 (L/Lref)^m.
# q changes only the stress exponent. All other parameters are fixed.
include(joinpath(@__DIR__, "..", "common", "PaperCommon.jl"))
const OUT = joinpath(PAPER_OUT, "supplementary", "m_q_stewart", run_label())
mkpath(OUT)
const RG = reynolds_grid(:open)
const MVAL = (1.0, 2.0, 3.0)
const QVAL = (0.25, 0.5, 1.0)
const TEND = PAPER_PROBE ? 12.0 : 30.0

# Main families change one exponent at a time; no unnecessary 3x3 crossing.
# Treated (B) and untreated (U) runs share m and q, so E_rel = Phi_B/Phi_U isolates killing.
jobs = [(Re, m, ST.q, "m", v) for Re in RG for m in MVAL for v in (:B, :U)]
append!(jobs, [(Re, ST.m, q, "q", v) for Re in RG for q in QVAL if q != ST.q for v in (:B, :U)])
function m_q_case(job)
    Re, m, q, family, v = job
    r = stewart_sim(Re; variant=v, T_campaign=TEND, T_obs_campaign=[TEND], m=m, q=q)
    s = r.s; o = s.obs[end]
    @printf("m/q %s %s m=%.2g q=%.2g Re=%.3g Btot=%.6g\n", family, v, m, q, Re, o.B_tot)
    return [(family, string(v), m, q, Re, r.U, r.tau, r.Bi, r.Bi_A, TEND, o.G, o.B_tot, o.R_post,
             o.Phi, o.L, o.kd, s.residual, s.L_residual, s.phi_max, PAPER_N, PAPER_DT_STEWART)]
end
rows = run_jobs(m_q_case, jobs, joinpath(OUT, "sensitivity_m_q_long.csv"),
    ["family", "variant", "m", "q", "Re", "U_m_s", "tau_w_Pa", "Bi_C", "Bi_A", "T_campaign",
     "G", "B_tot", "R_post", "Phi", "L", "kd", "mass_residual", "thickness_residual",
     "phi_max", "N", "dt"])
untreated = Dict((r[1], r[3], r[4], r[5]) => r for r in rows if r[2] == "U")
write_csv(joinpath(OUT, "sensitivity_m_q.csv"),
    ["family", "m", "q", "Re", "tau_w_Pa", "G", "B_tot", "G_untreated", "Btot_untreated", "Erel"],
    [(r[1], r[3], r[4], r[5], r[7], r[11], r[12], u[11], u[12], r[14] / u[14])
     for r in rows if r[2] == "B" for u in (untreated[(r[1], r[3], r[4], r[5])],)])
println("Saved: ", OUT)
