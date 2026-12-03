# Shared configuration for the paper numerical campaigns.
# The diagnostic driver reuses the BiofilmRobinModel step functions.
# Numerical equivalence with run_case must be verified by the test suite.
include(joinpath(@__DIR__, "PaperCampaign.jl"))
using .PaperCampaign
using BiofilmRobinModel
using Printf

const PAPER_ROOT = normpath(joinpath(@__DIR__, "..", ".."))
const PAPER_OUT = joinpath(PAPER_ROOT, "results", "paper")
const PAPER_PROBE = get(ENV, "PAPER_PROBE", "0") == "1"
const PAPER_DENSE = get(ENV, "PAPER_DENSE", "0") == "1"
const PAPER_N = PAPER_PROBE ? 40 : 320
# Restrict only the number of Re points, keeping N/dt/T and all physical parameters.
const PAPER_RE_LIMIT = parse(Int, get(ENV, "PAPER_RE_LIMIT", "0"))
const PAPER_DT_EXPLORATORY = PAPER_PROBE ? 0.01 : 2.0e-4
const PAPER_DT_STEWART = PAPER_PROBE ? 0.05 : 5.0e-3
const OPEN_PS = PSETS[:open]
const MICRO_PS = PSETS[:micro]

# ---------------------------------------------------------------------------
# Dimensionally reconstructed (Stewart-informed) open-flow reference
# ---------------------------------------------------------------------------
# Dimensional values from Stewart (1994), table 1. They are a parameter
# reference for an oxygen-limited film, not an experimental calibration.
const STEWART_DIM = (
    mu_max_per_h = 0.30,        # maximum growth rate (1/h)
    Y = 0.24,                   # yield
    K_s = 0.1,                  # half-saturation (mg/L)
    rho_x = 4700.0,             # effective biomass density rho_cell*phi_c (mg/L): 47000*0.10
    C_inf = 0.035,              # bulk oxygen (mg/L)
    D_C_fluid = 2.5e-9,         # oxygen diffusivity in water (m^2/s)
    D_A_fluid = 5.6e-10,        # antibiotic diffusivity in water (m^2/s)
    kd_hat_per_cm_h = 1.0,      # quadratic detachment coefficient (1/(cm h))
    nu = 1.0e-6, rho = 1000.0,  # water (m^2/s, kg/m^3)
)

"""
    stewart_reference(Da; ps=OPEN_PS)

Dimensionless groups of the reconstructed reference at a given Da.
D_C^b = D_C^f/alpha_o; Da = q_C L0^2/(D_C^b C_inf) with q_C = mu rho_x/Y fixes L0;
Lambda = mu L0^2/D_C^b; k_d,max/Lambda = kd_hat L0/mu; L_c = L0/(L0/L_c) keeps the
open-flow geometry ratio of `ps`. Both Biot numbers are scaled with D_C^b and
Sh ~ Sc^(1/3), so Bi_A/Bi_C = k_A/k_C = (D_A^f/D_C^f)^(2/3); this external
ratio eta is distinct from the intrabiofilm ratio beta = D_A^b/D_C^b.
One comparison unit t_cmp = (Lambda/0.2) t corresponds to 0.2/mu_max hours.
"""
function stewart_reference(Da::Float64; ps = OPEN_PS)
    d = STEWART_DIM
    mu = d.mu_max_per_h / 3600.0
    D_C_b = d.D_C_fluid / ps.alpha_o
    q_C = mu * d.rho_x / d.Y
    L0 = sqrt(Da * D_C_b * d.C_inf / q_C)
    Lambda = mu * L0^2 / D_C_b
    return (
        Da = Da, L0_m = L0, Lambda = Lambda,
        kd_ratio = (d.kd_hat_per_cm_h * 100.0 / 3600.0) * L0 / mu,
        Lc_m = L0 / ps.hb_over_lc,
        eta = (d.D_A_fluid / d.D_C_fluid)^(2.0 / 3.0),
        Sc_C = d.nu / d.D_C_fluid,
        Ktilde = d.K_s / d.C_inf,
        hours_per_unit = 0.2 / d.mu_max_per_h,
    )
end

"Open-flow parameter set of the reconstructed reference (own Sc_C and L_c)."
stewart_pset(ref) = merge(OPEN_PS, (Sc_C = ref.Sc_C, Lc_stress_m = ref.Lc_m))

const ST_REF = stewart_reference(180.0)
const ST = (
    Da = ST_REF.Da, Ktilde = ST_REF.Ktilde, Lambda = ST_REF.Lambda,
    beta_a = BASE.beta_Ab, eta = ST_REF.eta, Sc_C = ST_REF.Sc_C,
    A0 = BASE.A0_fig4, PiE0 = BASE.PiE0, p = 1.0, gamma = BASE.gamma_kill,
    kd_ratio = ST_REF.kd_ratio, m = 2.0, q = BASE.q,
    tstart_campaign = 6.0, T_campaign = 30.0, Lref = BASE.L0tilde,
    Lc_m = ST_REF.Lc_m, hours_per_unit = ST_REF.hours_per_unit,
)
@assert ST.Ktilde == OPEN_PS.Ktilde
const ST_F = 0.2 / ST.Lambda  # transforms comparison time to diffusion-time units

function reynolds_grid(cfg::Symbol; dense::Bool = PAPER_DENSE)
    ps = PSETS[cfg]
    grid = if PAPER_PROBE
        cfg === :open ? [1.0e3, 1.0e5, 1.0e6] : [0.1, 10.0, 1000.0]
    elseif dense
        cfg === :open ? sort(unique(vcat(ps.Re_fig4, collect(10.0 .^ (3:0.125:6))))) :
            sort(unique(vcat(ps.Re_fig4, collect(10.0 .^ (-1:0.125:3)))))
    else
        ps.Re_fig4
    end
    limit_re(grid)
end
limit_re(grid) = PAPER_RE_LIMIT > 0 ? grid[1:min(PAPER_RE_LIMIT, length(grid))] : grid

"Wall shear stress (Pa) and outer velocity U = Re nu/L_c (m/s) of an open set."
wall_shear_stress(Re::Float64, ps) = clean_stress(Re, ps)
flow_velocity(Re::Float64, ps) = Re * ps.nu / ps.Lc_stress_m

"""
    stewart_sim(Re; ...)

Stewart-informed reference at `Da` (default 180), with the Lambda, k_d,max/Lambda,
eta, Sc_C and L_c of `stewart_reference(Da)`. `T_campaign` is in comparison
units; the solver time is T_campaign*0.2/Lambda and treatment starts at
t_start = 6 comparison units. Variants: B treated, U untreated, C treated
without detachment, CU untreated without detachment. `Bi_C` and
`kd_fraction` (constant k_d = kd_fraction * k_d,max) override the flow closures
for the transfer/detachment decomposition. Probe mode is a *different numerical
test*, not a scientific simulation and must never be compared to production CSV.
"""
function stewart_sim(Re::Float64; variant::Symbol=:B, T_campaign::Float64=ST.T_campaign,
    T_obs_campaign::Vector{Float64}=Float64[], A0_factor::Float64=1.0,
    p::Float64=ST.p, PiE0::Float64=ST.PiE0, m::Float64=ST.m, q::Float64=ST.q,
    Re_ref::Float64=1.0e6, Da::Float64=ST.Da, ref=stewart_reference(Da),
    Lambda::Float64=ref.Lambda, kd_ratio::Float64=ref.kd_ratio, eta::Float64=ref.eta,
    Bi_C::Union{Nothing,Float64}=nothing, kd_fraction::Union{Nothing,Float64}=nothing,
    eps_hit::Vector{Float64}=Float64[])
    ps = stewart_pset(ref)
    F = 0.2 / Lambda
    Bi = Bi_C === nothing ? bi_from_re(Re, ps) : Bi_C
    is_untreated = variant in (:U, :CU)
    no_detachment = variant in (:C, :CU)
    kdmax = kd_ratio * Lambda
    kdl = (no_detachment || kd_fraction !== nothing) ? nothing :
        kd_callback(Re, ps; kdmax=kdmax, q=q, sref=sigma_ref(ps; Re_ref=Re_ref))
    kd_const = (no_detachment || kd_fraction === nothing) ? 0.0 : kd_fraction * kdmax
    # The m_exp factor is Lref^2*(L/Lref)^m, exactly matched to m=2 at L=Lref.
    s = simulate(; N=PAPER_N, dt=PAPER_DT_STEWART, Da=Da,
        Ktilde=ref.Ktilde, Lambda=Lambda, C_init=0.0, Lmin=1.0e-4,
        beta_Ab=ST.beta_a, PiE0=PiE0, kill_power=p, gamma_kill=ST.gamma,
        C_top_bc=:robin, C_top_robin_Bi=Bi, A_top_bc=:robin,
        A_top_robin_Bi=eta*Bi, A_step_time=ST.tstart_campaign*F,
        A_step_value=is_untreated ? 0.0 : ST.A0*A0_factor,
        k_d_law=kdl, k_d=kd_const, m_exp=m, L_ref=ST.Lref,
        Tfinal=T_campaign*F, T_obs=T_obs_campaign .* F,
        eps_hit=eps_hit, hist_every=10^9)
    return (s=s, Bi=Bi, Bi_A=eta*Bi, F=F, Lambda=Lambda, kdmax=kdmax, eta=eta,
            tau=wall_shear_stress(Re, ps), U=flow_velocity(Re, ps), Lc=ps.Lc_stress_m)
end

"""
Output subfolder: `full` for complete production campaigns, `re_limit_<n>` when
only the first n Reynolds numbers are run, `probe` for the reduced-resolution
smoke test. Only `full` output is exported to figure data by default.
"""
function run_label()
    PAPER_PROBE && return "probe"
    return PAPER_RE_LIMIT > 0 ? "re_limit_$(PAPER_RE_LIMIT)" : "full"
end
