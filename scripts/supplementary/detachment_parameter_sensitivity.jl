# Original supplementary stress/detachment sensitivities (exploratory family,
# Lambda = 0.2, antibiotic Dirichlet at the surface, T = 30).
# Kept separate from Stewart-informed Fig. 4 because parameters/protocol differ.
# Families: clogging closure (chi_H, Phi_c,ref) in the confined set and k_d,max in
# both sets. As in the original study, the detachment coefficient saturates,
# k_d = k_d,max min(1, sigma/sigma_ref)^q; the L^2 recession factor is not limited.
include(joinpath(@__DIR__, "..", "common", "PaperCommon.jl"))
const OUT=joinpath(PAPER_OUT,"supplementary","detachment_parameter_sensitivity",run_label())
mkpath(OUT)
const CHI_VALUES=PAPER_PROBE ? [0.1] : [0.05,0.10,0.20]
const PHI_REF_VALUES=PAPER_PROBE ? [0.2] : [0.15,0.20,0.30]
const KDMAX_VALUES=PAPER_PROBE ? [0.013] : [0.006,0.013,0.026]
const TEND=PAPER_PROBE ? 12.0 : 30.0

function calc_case(cfg,Da,Re,chi,phiref,kdmax)
    ps=PSETS[cfg]; Bi=bi_from_re(Re,ps)
    sref=sigma_ref(ps;phi_c_ref=phiref)
    kd=kd_callback(Re,ps;kdmax=kdmax,chi_H=chi,sref=sref,saturate=true)
    _,_,s=run_case(;N=PAPER_N,dt=PAPER_DT_EXPLORATORY,Tfinal=TEND,
        Da=Da,Ktilde=ps.Ktilde,Lambda=BASE.Lambda,Da_a=0.0,
        C_top_bc=:robin,C_top_robin_Bi=Bi,
        A_top_bc=:dirichlet,A_step_time=6.0,A_step_value=BASE.A0_fig4,
        k_d_law=kd,write_output=false,outdir=nothing,
        save_final_profiles=false)
    return (s.G_final,s.Phi_final/s.Phi_initial,s.R_final,s.L_final,
            s.conservation_residual,s.max_live_fraction)
end
jobs=Any[]
for Da in PSETS[:micro].Da_values, Re in reynolds_grid(:micro),
    chi in CHI_VALUES, phiref in PHI_REF_VALUES
    push!(jobs,("clogging",:micro,Da,Re,chi,phiref,0.013))
end
for cfg in (:open,:micro), Da in PSETS[cfg].Da_values,
    Re in reynolds_grid(cfg), kdmax in KDMAX_VALUES
    ps=PSETS[cfg]
    push!(jobs,("kdmax",cfg,Da,Re,ps.chi_H,ps.phi_c_ref,kdmax))
end
function detachment_case(job)
    kind,cfg,Da,Re,chi,phiref,kdmax=job
    vals=calc_case(cfg,Da,Re,chi,phiref,kdmax)
    return [(kind,String(cfg),Da,Re,bi_from_re(Re,PSETS[cfg]),chi,phiref,
             kdmax,TEND,vals...,PAPER_N,PAPER_DT_EXPLORATORY)]
end
run_jobs(detachment_case,jobs,joinpath(OUT,"detachment_parameter_sensitivity.csv"),
    ["family","config","Da","Re","Bi_C","chi_H","Phi_c_ref","kdmax","T",
     "G","B_tot","R_post","L","mass_residual","phi_max","N","dt"])
println("Saved: ", OUT)
