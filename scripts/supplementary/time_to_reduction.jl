# Paper SI: time to reduction of INTEGRATED LIVE BIOMASS, not sterilisation.
# t_hit = inf{t >= t_start : Phi(t)/Phi(t_start) <= eps}, eps in {0.5, 0.1, 0.01}
# (linear interpolation between steps); the figures use the exposure time t_hit - t_start.
# Exploratory regime (Lambda = 0.2), Robin (B) and Dirichlet (A) antibiotic transfer,
# constant doses A0 in {0.041, 0.08}, horizon Tmax = 400, N = 320, dt = 2e-4.
# Cells that do not reach eps by Tmax are right-censored: no time is imputed (NaN)
# and only R(Tmax) is retained.
include(joinpath(@__DIR__, "..", "common", "PaperCommon.jl"))
const OUT = joinpath(PAPER_OUT, "supplementary", "t_hit_exploratory", run_label())
mkpath(OUT)
const TMAX = PAPER_PROBE ? 10.0 : parse(Float64,get(ENV,"PAPER_THIT_TMAX","400.0"))
const DOSES = PAPER_PROBE ? [0.041] : [0.041,0.08]
const EPSILONS = [0.5, 0.1, 0.01]

function dagrid(cfg)
    PAPER_PROBE && return [PSETS[cfg].Da_values[2]]
    cfg === :open ? collect(10.0 .^ range(log10(20.0),log10(2000.0),length=10)) :
        collect(10.0 .^ range(log10(2.0),log10(200.0),length=10))
end
function regrid(cfg)
    PAPER_PROBE && return reynolds_grid(cfg)
    limit_re(cfg === :open ? collect(10.0 .^ (3:0.25:6)) : collect(10.0 .^ (-1:0.25:3)))
end
jobs = [(cfg,Da,Re,mode,A0) for cfg in (:open,:micro) for Da in dagrid(cfg)
        for Re in regrid(cfg) for mode in (:B,:A) for A0 in DOSES]
function thit_case(job)
    cfg,Da,Re,mode,A0 = job; ps=PSETS[cfg]; Bi=bi_from_re(Re,ps)
    kd=kd_callback(Re,ps)
    s=simulate(;N=PAPER_N,dt=PAPER_DT_EXPLORATORY,Tfinal=TMAX,
        Da=Da,Ktilde=ps.Ktilde,Lambda=BASE.Lambda,C_init=0.0,
        C_top_robin_Bi=Bi,A_top_bc=mode === :B ? :robin : :dirichlet,
        A_top_robin_Bi=Bi,A_step_time=BASE.tstart,A_step_value=A0,
        k_d_law=kd,eps_hit=EPSILONS,hist_every=10^9)
    # t_hit in absolute diffusion-time units; right-censored -> NaN.
    return [(String(cfg),String(mode),Da,Re,Bi,A0,BASE.tstart,TMAX,s.hit...,
             (s.hit .- BASE.tstart)...,(isnan.(collect(s.hit)))...,
             s.R_final,s.L_final,s.residual,s.phi_max,PAPER_N,PAPER_DT_EXPLORATORY)]
end
run_jobs(thit_case,jobs,joinpath(OUT,"t_hit.csv"),
    ["config","variant","Da","Re","Bi_C","A0","t_start","Tmax","t_hit_0p5","t_hit_0p1",
     "t_hit_0p01","exposure_0p5","exposure_0p1","exposure_0p01",
     "censored_0p5","censored_0p1","censored_0p01",
     "R_Tmax","L_Tmax","mass_residual","phi_max","N","dt"])
println("Saved: ", OUT)
