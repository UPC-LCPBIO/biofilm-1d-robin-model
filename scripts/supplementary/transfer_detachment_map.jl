# Paper SI control for Fig. 4: separate nutrient transfer from detachment.
# Stewart-informed reference (Da = 180, A0 = 0.041). The stress law k_d(Re) is
# replaced by a constant k_d = kd_fraction * k_d,max in the same recession
# velocity k_d L^2, and Bi_C is set independently of Re (Bi_A = eta Bi_C).
# Bi_C: 9 log-spaced values spanning [Bi_C(1e3), Bi_C(1e6)] of the flow curve;
# kd_fraction in {0, 1/32, ..., 1, 2}. Treated and untreated runs, T = 30 and 54.
# Points away from the flow curve are a model decomposition, not accessible flow states.
include(joinpath(@__DIR__, "..", "common", "PaperCommon.jl"))
const OUT = joinpath(PAPER_OUT, "supplementary", "transfer_detachment_map", run_label())
mkpath(OUT)
const ST_PS = stewart_pset(ST_REF)
const NBI = PAPER_PROBE ? 2 : 9
const BIS = exp.(range(log(bi_from_re(1.0e3, ST_PS)), log(bi_from_re(1.0e6, ST_PS)), length = NBI))
const KFR = PAPER_PROBE ? [0.0, 1.0] : [0.0, 1/32, 1/16, 1/8, 1/4, 1/2, 1.0, 2.0]
const T_OBS = PAPER_PROBE ? [12.0] : [30.0, 54.0]

function map_case(job)
    Bi, kf, v = job
    r = stewart_sim(NaN; variant = v, Bi_C = Bi, kd_fraction = kf,
                    T_campaign = maximum(T_OBS), T_obs_campaign = T_OBS)
    return [(Bi, r.Bi_A, kf, kf * r.kdmax, string(v), o.T / r.F, o.G, o.B_tot, o.R_post, o.Phi,
             r.s.Phi_tstart, o.P, o.K, o.D, r.s.residual, r.s.phi_max, PAPER_N, PAPER_DT_STEWART)
            for o in r.s.obs]
end
jobs = [(Bi, kf, v) for Bi in BIS for kf in KFR for v in (:B, :U)]
rows = run_jobs(map_case, jobs, joinpath(OUT, "transfer_detachment_map_long.csv"),
    ["Bi_C", "Bi_A", "kd_fraction", "kd", "variant", "T_campaign", "G", "B_tot", "R_post", "Phi",
     "Phi_tstart", "P", "K", "D", "mass_residual", "phi_max", "N", "dt"])

# E_rel = Phi_treated / Phi_untreated at identical (Bi_C, k_d, T).
untreated = Dict((r[1], r[3], round(r[6]; digits=6)) => r for r in rows if r[5] == "U")
write_csv(joinpath(OUT, "transfer_detachment_map.csv"),
    ["Bi_C", "kd_fraction", "T_campaign", "Erel", "G_treated", "Btot_treated", "G_untreated",
     "Btot_untreated"],
    [(r[1], r[3], r[6], r[10] / u[10], r[7], r[8], u[7], u[8])
     for r in rows if r[5] == "B" for u in (untreated[(r[1], r[3], round(r[6]; digits=6))],)])
println("Saved: ", OUT)
