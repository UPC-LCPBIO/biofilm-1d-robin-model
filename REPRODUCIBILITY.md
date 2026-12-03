# Reproducibility map

All commands are run from the repository root. `reproduce_paper.jl` runs the
scripts below in this order and then calls `scripts/tools/export_figure_data.py`.
Figure and table CSV files are written to `results/paper/figure_data/Figures/`.
Production settings are N = 320 grid nodes and Δt = 2×10⁻⁴ (exploratory campaign)
or Δt = 5×10⁻³ (Stewart-informed reference). Neutral thresholds R(T) = 1 are found by
Illinois false position with |R − 1| < 10⁻⁷ or a relative bracket below 10⁻⁶; every
threshold row records its status (`root`, `no_growth_at_zero`, `no_root_in_range`).

## Main text

| Result | Script (`--group`) | Figure data | Configuration |
|---|---|---|---|
| 1 Nutrient transfer and metabolic activation | `result_1_nutrient_transfer.jl`, `result_1_asymptotic_profiles.jl` (`result_1`) | `fig_1_data/` | Fixed thickness, Λ = 0.2, Da = 180, Π = 54, Bi_C ∈ {0.1, 1, 30}, Dirichlet A0 = 0.11, T = 30 |
| 2 Growth–killing transition | `result_2_transfer_regime_map.jl`, `supplementary/fig2_critical_contour.jl` (`result_2`) | `fig_2_data/` (map, cuts, root-found contour), `fig_sm_admissibility_data/` (37×34 map with max φ_ℓ, cells with φ_ℓ > 1) | Fixed thickness, Λ = 0.2, Da = 180, Π = 21, Bi_A = Bi_C, T = 30 |
| 3 Reynolds-dependent thresholds and loading law | `result_3_reynolds_threshold.jl` (`result_3`) | `fig_thresholds_data/`: `thr_open.csv`, `thr_micro.csv` (η = 1 and Dirichlet, T = 30), `collapse_campaign.csv` (all Robin/Dirichlet pairs with x, ρ − 1, F0(x) − 1 and relative deviation), `collapse_reference.csv` (Stewart-informed pairs), `thresholds_p.csv` (p ∈ {0, 0.5, 1, 2}), `F0_curve.csv` | Exploratory: Λ = 0.2, Sc_C = 1000, open Da ∈ {60, 180, 600}, confined Da ∈ {6, 18, 60}, T ∈ {12, 18, 30, 54} at η = 1; η ∈ {0.369, 0.4, 1.6} at T = 30. Stewart-informed: Da = 180, Re ∈ {10³, 10⁴, 10⁵}, T ∈ {12, 18, 30, 54} comparison units |
| 4 Transport–detachment competition | `result_4_stress_detachment.jl` (`result_4`) | `fig_control_data/control_T30.csv` | Stewart-informed open flow (below), 32 Re values in [10³, 10⁶], treated/untreated × with/without detachment, T = 30 comparison units (20 h) |

## Supplementary material

| Analysis | Script | Figure data | Configuration |
|---|---|---|---|
| Antibiotic consumption κ_A | `antibiotic_depletion.jl` | `fig_app_daa_data/` (profiles, diagnostics, thresholds, weak-depletion table) | Fixed thickness, Λ = 0.2, κ_A ∈ {0, 0.1, 0.3, 1, 3} |
| Original detachment parameters | `detachment_parameter_sensitivity.jl` | `fig_app_detachment_data/` | Moving boundary, Λ = 0.2, Dirichlet antibiotic, χ_H, Φ_c,ref, k_d,max families, saturated k_d |
| Erosion exponents m and q | `sensitivity_m_q.jl` | `fig_sm_mq_data/mq_Da180.csv` | Stewart-informed, m ∈ {1, 2, 3}, q ∈ {0.25, 0.5, 1}, treated and untreated |
| Activity exponent p and dose | `sensitivity_p_dose.jl` | `fig_pexp_data/` (`erel_p_Da{60,180,600}.csv`, `erel_dose_Da180.csv`, `erel_p_mref_alternative_Da180.csv`) | Stewart-informed at each Da, Π_p = 21 M_ref^(1−p), doses {0.5, 1, 2} × 0.041 |
| Transfer versus detachment | `transfer_detachment_map.jl` | `fig_sm_bikd_data/bikd_T30.csv`, `bikd_T54.csv` | Stewart-informed, 9 Bi_C × 8 constant k_d, treated and untreated |
| Time to reduction t_hit | `time_to_reduction.jl` | `fig_sm_thit_data/thit_open.csv`, `thit_micro.csv` | Λ = 0.2, Robin/Dirichlet, A0 ∈ {0.041, 0.08}, T_max = 400, ε ∈ {0.5, 0.1, 0.01}; the maps use ε = 0.1, A0 = 0.08, Robin, log₁₀(t_hit − t_start); censored cells have no time and keep R(T_max) |

The complete campaign tables (all variants, budget terms, residuals, φ_ℓ maxima)
remain in `results/paper/<main|supplementary>/<study>/full/`.

## Stewart-informed reference

`stewart_reference(Da)` in `scripts/common/PaperCommon.jl` derives the groups from
μ_max = 0.30 h⁻¹, Y = 0.24, K_s = 0.1 mg L⁻¹, ρ_x φ_c = (47000 mg L⁻¹) × 0.10 = 4700 mg L⁻¹, C_∞ = 0.035 mg L⁻¹,
D_C^f = 2.5×10⁻⁹ m² s⁻¹, D_A^f = 5.6×10⁻¹⁰ m² s⁻¹, k̂_d = 1 cm⁻¹ h⁻¹ and water
(Stewart 1994), with α_o = D_C^f/D_C^b = 1.111 and L0/L_c = 1.25×10⁻³. In the code,
`STEWART_DIM.rho_x` stores the **effective** density 4700 mg L⁻¹, not the intrinsic
cell density 47000 mg L⁻¹:

| Da | L0 (µm) | Λ | k_d,max/Λ | L_c (cm) |
|---|---|---|---|---|
| 60 | 53.8 | 1.072×10⁻⁴ | 0.0179 | 4.30 |
| 180 | 93.2 | 3.217×10⁻⁴ | 0.0311 | 7.46 |
| 600 | 170.2 | 1.072×10⁻³ | 0.0567 | 13.61 |

Common values: K = 2.857, Sc_C = 400, η = (D_A^f/D_C^f)^(2/3) = 0.369, β = 0.222,
A0 = 0.041, Π = 21, γ = 0.8, q = 0.5, m = 2, σ_ref = σ(Re = 10⁶). Simulation time is
mapped to comparison units by t_cmp = (Λ/0.2) t; one unit is 0.2/μ_max = 0.667 h, and
treatment starts at t_cmp = 6 (4 h). The reference is a parameter reconstruction,
not an experimental calibration; wall stresses above a few pascal are closure
extrapolations.

## Run times

Measured with 16 threads at production resolution:

| Script | Cases | Time |
|---|---|---|
| `result_1_*` | 3 runs + analytical profiles | 1 min |
| `result_2_transfer_regime_map.jl` | 56 | 2 min |
| `supplementary/fig2_critical_contour.jl` | 37 thresholds + 1258 | 7 min |
| `result_3_reynolds_threshold.jl` | 1221 + 24 + 24 thresholds | 70 min |
| `result_4_stress_detachment.jl` | 128 | 15 min |
| `supplementary/antibiotic_depletion.jl` | 40 thresholds | 2 min |
| `supplementary/detachment_parameter_sensitivity.jl` | 423 | 1 min |
| `supplementary/sensitivity_m_q.jl` | 110 | 13 min |
| `supplementary/sensitivity_p_dose.jl` | 275 | 66 min |
| `supplementary/transfer_detachment_map.jl` | 144 | 27 min |
| `supplementary/time_to_reduction.jl` | 1200 | 65 min |

The complete reproduction takes about 4.5 h. Completed campaigns are reused when
a script is rerun (see README).

## Numerical checks

`Pkg.test()` checks discrete conservation, boundary conditions, the moving mesh,
grid refinement, the equivalence of `simulate` and `run_case`, the dimensional
reconstruction and closures, and campaign resumption. Every campaign CSV reports
the biomass-budget residual and the maximum live fraction.
