# Paper SI: metabolic dependence p and antibiotic dose (Stewart-informed reference).
# At p != 1 use Pi_p = Pi_1 * M_ref^(1-p), making all laws coincide at M_ref.
# M_ref is the biomass-weighted activity at treatment onset in an untreated
# biofilm at Re = 1e4, computed for each Da with its own reconstruction
# (L0, Lambda, k_d,max/Lambda, L_c). Families:
#   * p in {0, 0.5, 1, 2} at Da in {60, 180, 600}, dose 1x;
#   * doses {0.5, 1, 2} x A0 for every p at Da = 180;
#   * alternative normalisation (surface activity at Re = 1e5) for p in {0, 2}, Da = 180.
# E_rel = Phi_treated(T)/Phi_untreated(T) at identical Re and mechanics.
include(joinpath(@__DIR__, "..", "common", "PaperCommon.jl"))
const OUT = joinpath(PAPER_OUT, "supplementary", "p_dose_stewart", run_label())
mkpath(OUT)
const RG = reynolds_grid(:open)
const TEND = PAPER_PROBE ? 12.0 : 30.0
const PVAL = (0.0, 0.5, 1.0, 2.0)
const DVAL = (0.5, 1.0, 2.0)
const DAVAL = PAPER_PROBE ? (180.0,) : (60.0, 180.0, 600.0)

# Activity of the untreated film at treatment onset, same solver and onset time.
function onset_activity(Da, Re)
    r = stewart_sim(Re; Da=Da, variant=:U, T_campaign=ST.tstart_campaign)
    e = similar(r.s.C_final)
    BiofilmRobinModel.monod!(e, r.s.C_final, ST.Ktilde)
    w = BiofilmRobinModel.make_reference_grid(PAPER_N).weights
    return (weighted = sum(e .* r.s.phi_final .* w) / sum(r.s.phi_final .* w), surface = e[end])
end
const MREF = Dict(Da => onset_activity(Da, 1.0e4).weighted for Da in DAVAL)
const MREF_ALT = onset_activity(180.0, 1.0e5).surface
for Da in DAVAL
    @assert 0.0 < MREF[Da] < 1.0
    println("M_ref(Da=$Da, untreated, Re=1e4, t=t_start) = ", MREF[Da])
end
println("Alternative M_ref(Da=180, surface, Re=1e5) = ", MREF_ALT)

# (Da, Re, p, dose, normalisation); p = 1 is independent of M_ref.
jobs = Any[]
for Da in DAVAL, Re in RG
    push!(jobs, (Da, Re, NaN, 0.0, "untreated"))
    for p in PVAL, d in (Da == 180.0 ? DVAL : (1.0,))
        push!(jobs, (Da, Re, p, d, "weighted_Re1e4"))
    end
end
PAPER_PROBE || append!(jobs, [(180.0, Re, p, 1.0, "surface_Re1e5") for Re in RG for p in (0.0, 2.0)])
sort!(jobs; by = j -> j[1])   # Da = 60 (longest) first

function p_dose_case(job)
    Da, Re, p, d, norm = job
    if norm == "untreated"
        r = stewart_sim(Re; Da=Da, variant=:U, T_campaign=TEND, T_obs_campaign=[TEND])
        Mr, Pi_p = NaN, NaN
    else
        Mr = norm == "surface_Re1e5" ? MREF_ALT : MREF[Da]
        Pi_p = ST.PiE0 * Mr^(1.0 - p)
        r = stewart_sim(Re; Da=Da, variant=:B, T_campaign=TEND, T_obs_campaign=[TEND],
                        p=p, PiE0=Pi_p, A0_factor=d)
    end
    s = r.s; o = s.obs[end]
    return [(Da, Re, r.U, r.tau, r.Lc, r.Lambda, r.kdmax, norm, p, d, ST.A0 * d, Mr, Pi_p,
             r.Bi, r.Bi_A, TEND, o.G, o.B_tot, o.R_post, o.Phi, s.residual, s.phi_max,
             PAPER_N, PAPER_DT_STEWART)]
end
const HEADER = ["Da", "Re", "U_m_s", "tau_w_Pa", "Lc_m", "Lambda", "kdmax", "normalisation", "p",
    "dose_factor", "A0", "M_ref", "PiE0_p", "Bi_C", "Bi_A", "T_campaign", "G", "B_tot", "R_post",
    "Phi", "mass_residual", "phi_max", "N", "dt"]
rows = run_jobs(p_dose_case, jobs, joinpath(OUT, "sensitivity_p_dose_long.csv"), HEADER)

# Relative treatment effect against the untreated control at the same Da and Re.
col(name) = findfirst(==(name), HEADER)
untreated = Dict((r[col("Da")], r[col("Re")]) => r for r in rows if r[col("normalisation")] == "untreated")
erel = Any[]
for r in rows
    r[col("normalisation")] == "untreated" && continue
    u = untreated[(r[col("Da")], r[col("Re")])]
    push!(erel, (r[col("Da")], r[col("Re")], r[col("tau_w_Pa")], r[col("normalisation")],
                 r[col("p")], r[col("dose_factor")], r[col("A0")], r[col("M_ref")], r[col("PiE0_p")],
                 r[col("B_tot")], u[col("B_tot")], r[col("B_tot")] / u[col("B_tot")],
                 r[col("Phi")] / u[col("Phi")]))
end
write_csv(joinpath(OUT, "sensitivity_p_dose.csv"),
    ["Da", "Re", "tau_w_Pa", "normalisation", "p", "dose_factor", "A0", "M_ref", "PiE0_p",
     "B_tot", "Btot_untreated", "Erel_Btot", "Erel"], erel)
write_csv(joinpath(OUT, "M_ref.csv"), ["Da", "Re_reference", "tstart_campaign", "M_ref", "definition"],
    vcat([(Da, 1e4, ST.tstart_campaign, MREF[Da], "biomass_weighted_untreated") for Da in DAVAL],
         [(180.0, 1e5, ST.tstart_campaign, MREF_ALT, "surface_untreated")]))
println("Saved: ", OUT)
