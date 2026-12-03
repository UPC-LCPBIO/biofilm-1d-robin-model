# Reproduce supplementary S3: weak-depletion table and diagnostic stationary
# penetration/critical-dose plots. Uses the official run_case, not a surrogate.
# The historical CSV contained bracket-limited estimates at low Bi; comparisons
# MUST distinguish a true root from a capped/nonbracketed case.
include(joinpath(@__DIR__, "..", "common", "PaperCommon.jl"))
const OUT=joinpath(PAPER_OUT,"supplementary","antibiotic_depletion",run_label())
mkpath(OUT)
const DIAGNOSTIC=PAPER_PROBE ? [0.0,0.1] : [0.0,0.1,0.3,1.0,3.0]
const WEAK=PAPER_PROBE ? [0.0,0.1] : [0.0,1e-3,1e-2,0.1]
const BI_VALUES=PAPER_PROBE ? [0.1,1.0] : [0.03,0.1,0.3,1.0,3.0,10.0,30.0,100.0]
const BETA=BASE.beta_Ab
const H=BASE.L0tilde
const PHI0=BASE.live_frac0

function antibiotic_profile(z, Daa; BiA=1.0)
    Daa==0.0 && return 1.0
    m=sqrt(Daa*PHI0/BETA)
    BiA*cosh(m*z)/(BiA*cosh(m*H)+BETA*m*sinh(m*H))
end
labels=Dict(0.0=>"0",0.1=>"0p1",0.3=>"0p3",1.0=>"1",3.0=>"3")
prof=[]
for z in range(0.0,H,length=201)
    push!(prof,(z,(antibiotic_profile(z,Daa) for Daa in DIAGNOSTIC)...))
end
write_csv(joinpath(OUT,"analytical_antibiotic_profiles.csv"),
    vcat(["ztilde"],["Arel_Daa"*labels[d] for d in DIAGNOSTIC]),prof)

function rpost(Bi,Daa,A0; mechanism=false)
    if mechanism
        _,_,s=run_case(;N=PAPER_N,dt=PAPER_DT_EXPLORATORY,Tfinal=30.0,
            fixed_thickness=true,Da=180.0,Da_a=Daa,Ktilde=OPEN_PS.Ktilde,
            C_top_robin_Bi=Bi,C_top_bc=:robin,A_top_bc=:dirichlet,
            A_step_time=6.0,A_step_value=0.11,PiE0=54.0,
            write_output=false,outdir=nothing)
    else
        _,_,s=run_case(;N=PAPER_N,dt=PAPER_DT_EXPLORATORY,Tfinal=30.0,
            fixed_thickness=true,Da=180.0,Da_a=Daa,Ktilde=OPEN_PS.Ktilde,
            C_top_robin_Bi=Bi,C_top_bc=:robin,A_top_bc=:robin,
            A_top_robin_Bi=Bi,A_step_time=6.0,A_step_value=A0,PiE0=21.0,
            write_output=false,outdir=nothing)
    end
    return s.R_final
end
function depletion_threshold(job)
    d,Bi=job
    c=critical_A0(A0->rpost(Bi,d,A0); A_hi0=0.06, A_max=2.0)
    @printf("depletion Daa=%.2g Bi=%.3g Acrit=%.6g (%s)\n",d,Bi,c.A0crit,c.status)
    return [(d,Bi,c.A0crit,c.status,c.residual,c.nevals)]
end
rows=run_jobs(depletion_threshold,[(d,Bi) for d in DIAGNOSTIC for Bi in BI_VALUES],
    joinpath(OUT,"antibiotic_depletion_threshold_long.csv"),
    ["Da_a","Bi","A0crit","status","residual","nevals"])
# Stationary penetration diagnostics (Bi_A = 1 profile) and threshold range over Bi.
diag=[]
for d in DIAGNOSTIC
    m=sqrt(d*PHI0/BETA)
    acrit=[r[3] for r in rows if r[1]==d && r[4]=="root"]
    push!(diag,(d,"Daa"*labels[d],m,m*H,d==0.0 ? NaN : 1/m,antibiotic_profile(0.0,d),
                antibiotic_profile(H,d),minimum(acrit),maximum(acrit)))
end
write_csv(joinpath(OUT,"antibiotic_depletion_diagnostics.csv"),
    ["Da_a","plot_label","mA","mA_H","ellA_tilde","A_bottom_over_Ainf","A_surface_over_Ainf",
     "min_A0crit","max_A0crit"],diag)
# Weak-depletion mechanism table; Figure 1 has Dirichlet antibiotic.
mech=[]
for Bi in (0.1,1.0,30.0), Daa in WEAK
    if PAPER_PROBE && Bi==30.0;continue;end
    push!(mech,(Bi,Daa,rpost(Bi,Daa,0.11; mechanism=true)))
end
write_csv(joinpath(OUT,"weak_depletion_mechanism.csv"),
    ["Bi_C","Da_a","R_post"],mech)
println("Saved: ", OUT)
