# Paper Fig. 3: Reynolds-dependent critical dose A0crit(Re, Da) in the
# fixed-thickness model (C(z,0)=1, Pi=21) and the loading law
#   rho = A0crit(Robin)/A0crit(Dirichlet) ~ F0(x) = [1 - (1-e^-x)/x]^-1,  x = Bi_A T_w / L.
# (1) Exploratory campaign (Lambda = 0.2, Sc_C = 1000), Bi_A = eta Bi_C(Re):
#     * eta = 1 (main formulation) and Dirichlet limit, T in {12,18,30,54} (t_start=6)
#     * eta = (D_A^f/D_C^f)^(2/3) (transport-derived), 0.4 and 1.6 at T = 30
# (2) Stewart-informed reference (Da = 180), Robin/Dirichlet pairs at
#     Re in {1e3,1e4,1e5}, T in {12,18,30,54} comparison units.
# (3) Activity exponent p in {0,0.5,1,2}: Robin/Dirichlet pairs (Lambda = 0.2,
#     Da = 180, eta = 1, T = 30, Pi = 21) testing the loading law for p != 1.
# Also stores pre-treatment state descriptors used in the collapse analysis.
# Run: julia -t 8 --project=. scripts/result_3_reynolds_threshold.jl
include(joinpath(@__DIR__, "common", "PaperCommon.jl"))
using Printf
const BRM = PaperCampaign.BRM

const NN = PAPER_N
const DT = PAPER_DT_EXPLORATORY
const OUT = joinpath(PAPER_OUT, "main", "fig3_coupled", run_label())
mkpath(OUT)
const GH = git_hash()

function Re_grid(cfg)
    PAPER_PROBE && return reynolds_grid(cfg)
    grid = cfg === :open ?
      sort(unique(vcat(PSETS[:open].Re_fig3, 10.0 .^ (3:0.25:6)))) :
      sort(unique(vcat(PSETS[:micro].Re_fig3, 10.0 .^ (-1:0.25:3))))
    return limit_re(grid)
end

function Rpost(cfg, Re, Da, mode, eta, T, A0)
    ps = PSETS[cfg]
    Bi = bi_from_re(Re, ps)
    s = simulate(; fixed_thickness = true, N = NN, dt = DT, Da = Da, Ktilde = ps.Ktilde,
        C_init = 1.0, Lmin = 1.0e-8, C_top_robin_Bi = Bi,
        A_top_bc = mode, A_top_robin_Bi = eta * Bi, A_step_value = A0,
        Tfinal = T, hist_every = 10^9)
    return s.R_final
end

# ---------------------------------------------------------------- (1) campaign
jobs = Any[]
for cfg in (:open, :micro), Da in PSETS[cfg].Da_values, Re in Re_grid(cfg)
    for T in (PAPER_PROBE ? (12.0,) : (12.0, 18.0, 30.0, 54.0)), mode in (:robin, :dirichlet)
        push!(jobs, (cfg, Re, Da, mode, 1.0, T))
    end
    PAPER_PROBE && continue
    # eta = 1 is the main equal-transfer test; the transport-derived eta and the
    # 0.4/1.6 bracket are added at T = 30, not substituted.
    for eta in (ST.eta, 0.4, 1.6)
        push!(jobs, (cfg, Re, Da, :robin, eta, 30.0))
    end
end
sort!(jobs; by = j -> -j[6])   # longest jobs first for load balance

function campaign_threshold(job)
    cfg, Re, Da, mode, eta, T = job
    c = critical_A0(A0 -> Rpost(cfg, Re, Da, mode, eta, T, A0); A_hi0 = 0.06)
    @printf("%s Re=%.3g Da=%g %s eta=%.4g T=%g -> A0crit=%.6f (%s, %d evals)\n",
        cfg, Re, Da, mode, eta, T, c.A0crit, c.status, c.nevals)
    return [(cfg, Re, bi_from_re(Re, PSETS[cfg]), Da, mode, eta, T, T - 6.0, c.A0crit, c.status,
             c.residual, c.Alo, c.Ahi, c.nevals, c.monotone, NN, DT, GH)]
end
run_jobs(campaign_threshold, jobs, joinpath(OUT, "thresholds.csv"),
    ["config", "Re", "Bi_C", "Da", "A_bc", "eta", "T", "dt_treat", "A0crit", "status",
     "residual", "Alo", "Ahi", "nevals", "monotone", "N", "dt", "git"])

# ------------------------------------------------------- (2) Stewart-informed
const ST_PS = stewart_pset(ST_REF)
function stewart_threshold(job)
    Re, T, mode = job
    Bi = bi_from_re(Re, ST_PS)
    R(a) = simulate(; fixed_thickness = true, N = NN, dt = PAPER_DT_STEWART, Da = ST.Da,
        Ktilde = ST.Ktilde, Lambda = ST.Lambda, beta_Ab = ST.beta_a, C_init = 1.0, Lmin = 1.0e-8,
        C_top_robin_Bi = Bi, A_top_bc = mode, A_top_robin_Bi = ST.eta * Bi, A_step_value = a,
        A_step_time = ST.tstart_campaign * ST_F, Tfinal = T * ST_F, hist_every = 10^9).R_final
    c = critical_A0(R; A_hi0 = 0.06)
    x = ST.eta * Bi * (T - ST.tstart_campaign) * ST_F / BASE.L0tilde
    @printf("Stewart Re=%.3g T=%g %s -> A0crit=%.7f (%s)\n", Re, T, mode, c.A0crit, c.status)
    return [(Re, Bi, ST.eta * Bi, ST.Lambda, ST.eta, mode, T, T - ST.tstart_campaign, x,
             c.A0crit, c.status, c.residual, c.nevals, c.monotone, NN, PAPER_DT_STEWART, GH)]
end
stewart_jobs = PAPER_PROBE ? [(1.0e3, 12.0, m) for m in (:robin, :dirichlet)] :
    [(Re, T, m) for Re in limit_re([1.0e3, 1.0e4, 1.0e5]) for T in (12.0, 18.0, 30.0, 54.0)
     for m in (:robin, :dirichlet)]
run_jobs(stewart_threshold, sort(stewart_jobs; by = j -> -j[2]),
    joinpath(OUT, "thresholds_stewart.csv"),
    ["Re", "Bi_C", "Bi_A", "Lambda", "eta", "A_bc", "T_campaign", "Tw_campaign", "x",
     "A0crit", "status", "residual", "nevals", "monotone", "N", "dt", "git"])

# ------------------------------------------------ (3) activity exponent p
function p_threshold(job)
    Re, p, mode = job
    Bi = bi_from_re(Re, OPEN_PS)
    sim(a) = simulate(; fixed_thickness = true, N = NN, dt = DT, Da = 180.0, Ktilde = OPEN_PS.Ktilde,
        C_init = 1.0, Lmin = 1.0e-8, C_top_robin_Bi = Bi, A_top_bc = mode, A_top_robin_Bi = Bi,
        A_step_value = a, Tfinal = 30.0, kill_power = p, PiE0 = BASE.PiE0, hist_every = 10^9)
    c = critical_A0(a -> sim(a).R_final; A_hi0 = 0.03)
    phimax = isnan(c.A0crit) ? NaN : sim(c.A0crit).phi_max
    @printf("p-threshold Re=%.3g p=%g %s -> A0crit=%.7g (%s)\n", Re, p, mode, c.A0crit, c.status)
    return [(Re, Bi, p, mode, 30.0, Bi * 24.0 / BASE.L0tilde, c.A0crit, c.status, c.residual,
             c.nevals, c.monotone, phimax, NN, DT, GH)]
end
p_jobs = PAPER_PROBE ? [(1.0e3, 1.0, m) for m in (:robin, :dirichlet)] :
    [(Re, p, m) for Re in limit_re([1.0e3, 1.0e4, 1.0e5]) for p in (0.0, 0.5, 1.0, 2.0)
     for m in (:robin, :dirichlet)]
run_jobs(p_threshold, p_jobs, joinpath(OUT, "thresholds_p.csv"),
    ["Re", "Bi_C", "p", "A_bc", "T", "x", "A0crit", "status", "residual", "nevals", "monotone",
     "phi_max_at_threshold", "N", "dt", "git"])

# ------------------------- pre-treatment descriptors (state at t_start, A0-independent)
if !PAPER_PROBE
    pre = [(cfg, Re, Da) for cfg in (:open, :micro) for Da in PSETS[cfg].Da_values for Re in Re_grid(cfg)]
    out = Vector{Any}(undef, length(pre))
    Threads.@threads for i in eachindex(pre)
        cfg, Re, Da = pre[i]
        ps = PSETS[cfg]; Bi = bi_from_re(Re, ps)
        s = simulate(; fixed_thickness = true, N = NN, dt = DT, Da = Da, Ktilde = ps.Ktilde,
            C_init = 1.0, C_top_robin_Bi = Bi, A_top_robin_Bi = Bi, A_step_value = 0.0,
            Tfinal = 6.0, snap_times = [6.0], hist_every = 10^9)
        sn = s.snaps[6.0]
        g = BRM.make_reference_grid(NN).weights
        Mphi = BRM.weighted_sum(sn.e .* sn.phi, g)
        Mphig = BRM.weighted_sum(sn.e .* sn.phi .^ 0.8, g)
        phig = BRM.weighted_sum(sn.phi .^ 0.8, g); phi1 = BRM.weighted_sum(sn.phi, g)
        out[i] = (cfg, Re, Bi, Da, s.Phi_final, Mphi / (21.0 * Mphig), phi1 / (21.0 * phig),
                  BRM.weighted_sum(sn.e, g), maximum(sn.phi))
    end
    write_csv(joinpath(OUT, "pretreatment_state.csv"),
        ["config", "Re", "Bi_C", "Da", "Phi_tstart", "A_inst_Mweighted", "A_inst_unweighted",
         "Mbar", "phi_max"], out)
end
println("Saved: ", OUT)
