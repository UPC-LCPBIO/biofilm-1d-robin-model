# Biofilm 1D Robin model

This repository contains the one-dimensional biofilm model used to generate the computational results of the manuscript on transport-controlled biofilm survival under flow.

The model describes nutrient transport, antibiotic transport, live-biomass dynamics, growth-induced velocity and, when enabled, stress-based detachment through a moving biofilm thickness. The interfacial exchange with the surrounding fluid is represented through Robin-type transfer conditions.

## Repository structure

```text
biofilm-1d-robin-model/
├── Project.toml
├── README.md
├── REPRODUCIBILITY.md          # result -> script -> CSV map and run times
├── src/                        # model and solver (package BiofilmRobinModel)
│   ├── BiofilmRobinModel.jl
│   ├── parameters.jl
│   ├── grid.jl
│   ├── linear_solvers.jl
│   ├── transport.jl
│   ├── growth_velocity.jl
│   ├── hydrodynamics.jl
│   ├── solver.jl
│   └── campaigns.jl
├── scripts/
│   ├── reproduce_paper.jl      # entry point
│   ├── result_1_nutrient_transfer.jl
│   ├── result_1_asymptotic_profiles.jl
│   ├── result_2_transfer_regime_map.jl
│   ├── result_3_reynolds_threshold.jl
│   ├── result_4_stress_detachment.jl
│   ├── common/                 # shared paper configuration and campaign driver
│   │   ├── PaperCampaign.jl
│   │   └── PaperCommon.jl
│   ├── supplementary/          # supplementary-material campaigns
│   └── tools/
│       └── export_figure_data.py
└── test/
```

The package is loaded as `using BiofilmRobinModel`; `run_case` in `src/solver.jl`
integrates the model. The paper campaigns use `simulate` in
`scripts/common/PaperCampaign.jl`, an instrumented copy of the same time loop
built from the package step functions that adds observation times, budget
terms, first-hitting times and the generalised erosion exponent. Its numerical
equivalence with `run_case` is part of the test suite. The Reynolds-number
closures used in the paper (transfer, wall stress, detachment) and the
dimensional reconstruction of the Stewart-informed reference are defined in
`scripts/common/`. `src/hydrodynamics.jl` and `src/campaigns.jl` contain generic
helpers with a different normalisation and are not used by the paper scripts.

The `results/` directory is not tracked. The scripts create the required output folders when they are executed.

## Model summary

The biofilm is represented on a one-dimensional domain

$$
0 \leq \tilde z \leq \tilde L(\tilde t)
$$

where $\tilde C$ is the nutrient concentration, $\tilde A$ is the antibiotic concentration, $\phi_\ell$ is the live-biomass fraction, $\tilde v$ is the growth-induced velocity and $\tilde L$ is the biofilm thickness.

The nondimensional governing equations are

```math
\frac{\partial \tilde C}{\partial \tilde t}
=
\frac{\partial^2 \tilde C}{\partial \tilde z^2}
-
Da\,e(\tilde C)\,\phi_\ell
```

```math
\frac{\partial \tilde A}{\partial \tilde t}
=
\beta_a\frac{\partial^2 \tilde A}{\partial \tilde z^2}
-
D_{aa}\tilde A\phi_\ell
```

```math
\frac{\partial \phi_\ell}{\partial \tilde t}
+
\frac{\partial}{\partial \tilde z}\left(\tilde v\phi_\ell\right)
=
\Lambda e(\tilde C)\phi_\ell
-
\Lambda\Pi_E(e)\tilde A\phi_\ell^{\gamma_{\mathrm{kill}}}
```

with

```math
\frac{\partial \tilde v}{\partial \tilde z}
=
\Lambda e(\tilde C)\phi_\ell,
\qquad
\frac{d\tilde L}{d\tilde t}
=
\tilde v(\tilde L,\tilde t)-k_d\tilde L^2
```

The nutrient activation and antibiotic killing modulation are

$$
e(\tilde C)=\frac{\tilde C}{\tilde C+\tilde K},
\qquad
\Pi_E(e)=\Pi_{E0}e^p
$$

At the substratum, zero-flux conditions are imposed for nutrient and antibiotic, and the biomass velocity is set to zero. At the biofilm-fluid interface, nutrient and antibiotic exchange are imposed through Robin-type transfer laws when the corresponding transfer mode is enabled.

## Numerical method

The moving physical domain is mapped to the fixed computational interval using
$\xi=\tilde z/\tilde L(\tilde t)$. The live-biomass balance is written in
conservative arbitrary Lagrangian–Eulerian (ALE) form:

$$
\frac{\partial (\tilde L\phi_\ell)}{\partial\tilde t}
+\frac{\partial}{\partial\xi}
\left[(\tilde v-\xi\dot{\tilde L})\phi_\ell\right]
=\tilde L\left(\Lambda e(\tilde C)\phi_\ell
-\Lambda\Pi_{E0}e(\tilde C)^p\tilde A\phi_\ell^{\gamma_{\mathrm{kill}}}\right).
$$

Node-centered finite volumes use half-width boundary control volumes. Shared
upwind fluxes give a telescoping discrete biomass balance. At the moving
surface the outward relative velocity is the detachment speed
$\tilde v(\tilde L)-\dot{\tilde L}=k_d\tilde L^2$.

Nutrient and antibiotic equations use the corresponding ALE transformation,
with implicit diffusion, explicit geometric fluxes and reactions, and Robin
exchange implemented as a boundary flux in the top half-volume. Dirichlet
boundaries are supported as well. The time integrator is first-order IMEX;
upwind biomass transport is first-order in space. No remapping between physical
grids is needed.

For `fixed_thickness=true`, the original nonexpanding, nonadvecting biomass
model is retained for the first three paper studies. Because that reduced
configuration suppresses volumetric expansion, it does **not** generally enforce
$\phi_\ell\leq1$ under unrestricted growth; this is a modeling limitation,
not a guarantee of the numerical method. The moving-boundary discretization
should also be monitored for small violations of local volume-fraction bounds.

Biomass diagnostics returned by `run_case` include integrated growth, killing,
detachment and any amount restored by positivity clipping. The conservation
residual accounts for that last correction; a small residual alone does not
establish positivity, convergence or physical validity.

### Automated checks

Run the package tests with:

```bash
julia --project=. -e 'using Pkg; Pkg.test()'
```

The tests cover discrete conservation, moving-mesh geometric consistency,
boundary conditions, the output interface, diffusion-grid refinement, the
equivalence between `simulate` and `run_case` (including the erosion exponents
m = 1, 2, 3), the dimensional reconstruction, the stress and detachment
closures, and resumable campaigns.

## Installation

The code uses only Julia standard-library packages listed in `Project.toml`
(Julia 1.10 or later). The figure-data exporter uses Python 3 without extra packages.

```bash
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

## Reproducing the results

Run everything (simulations and figure-data export) with:

```bash
julia -t 16 --project=. scripts/reproduce_paper.jl
```

The thread count given with `-t` is passed to every script. Groups or single
scripts can be selected:

```bash
julia -t 16 --project=. scripts/reproduce_paper.jl --group main
julia -t 16 --project=. scripts/reproduce_paper.jl --group supplementary
julia -t 16 --project=. scripts/reproduce_paper.jl --group result_3
julia -t 16 --project=. scripts/reproduce_paper.jl --group time_to_reduction
julia --project=. scripts/reproduce_paper.jl --list
```

Each script can also be run directly, for example
`julia -t 16 --project=. scripts/result_4_stress_detachment.jl`, followed by
`python3 scripts/tools/export_figure_data.py`.

**Outputs.** Results 1 and 2 write to `results/raw/`; all other campaigns write
to `results/paper/<main|supplementary>/<study>/full/`. The exporter reshapes the
completed campaigns into the CSV files read by the figures and tables,
`results/paper/figure_data/Figures/<figure>_data/`.

**Long campaigns and resuming.** Campaigns store every finished case in
`<name>.csv.partial` while running. If a run is interrupted, rerunning the same
command skips the stored cases. The final `<name>.csv` is written only when all
cases are complete, so an incomplete campaign never appears as a result and is
never exported. A completed campaign keeps its job log (`<name>.csv.jobs`) and
is reused, not recomputed, when its script runs again; delete the study folder
under `results/` to force recomputation (for example after changing the code).
The short scripts that write to `results/raw/` (Result 1 and the Result 2 map)
are always recomputed. Run times are listed in
`REPRODUCIBILITY.md`.

**Partial runs.** `PAPER_RE_LIMIT=n` keeps the resolution, time step and all
parameters but runs only the first n Reynolds numbers; the output goes to
`re_limit_<n>/` folders and is exported to `results/paper/figure_data_re_limit_<n>/`.
`PAPER_PROBE=1` is a reduced-resolution smoke test of the pipeline; its output
(`probe/`) must not be used as scientific data.

## Configurations

| Result | Configuration |
|---|---|
| 1 Nutrient transfer and metabolic activation | Fixed thickness, Λ = 0.2, Da = 180, Π = 54, Bi_C ∈ {0.1, 1, 30}, antibiotic Dirichlet A0 = 0.11 |
| 2 Growth–killing transition | Fixed thickness, Λ = 0.2, Da = 180, Π = 21, Bi_A = Bi_C = Bi; neutral contour R = 1 and φ_ℓ > 1 admissibility check |
| 3 Reynolds-dependent thresholds | Fixed thickness, Λ = 0.2, Sc_C = 1000, Bi_A = η Bi_C(Re) with η = 1, transport-derived η, 0.4, 1.6, and the Dirichlet limit; Stewart-informed pairs; loading law F0(x) |
| 4 Transport–detachment competition | Moving boundary, Stewart-informed open flow: Da = 180, Λ = 3.217×10⁻⁴, η = 0.369, Sc_C = 400, k_d,max/Λ = 0.0311, L_c = 7.46 cm, q = 0.5, m = 2 |

The Stewart-informed groups are computed in `stewart_reference(Da)`
(`scripts/common/PaperCommon.jl`) from the dimensional parameters of
Stewart (1994): μ_max, Y, K_s, effective biomass density ρ_xφ_c, C_∞, the oxygen and antibiotic diffusivities
in water and the quadratic detachment coefficient. Both Biot numbers are scaled
with the biofilm nutrient diffusivity, so η = Bi_A/Bi_C = (D_A^f/D_C^f)^(2/3) is the
ratio of external transfer coefficients and differs from the intrabiofilm
ratio β = D_A^b/D_C^b. The outer length L_c = L0/(L0/L_c) converts Re into
the velocity U = Re ν/L_c and the wall stress τ_w = ½ρU²C_f; it cancels in the
normalised detachment law k_d = k_d,max min(1, σ/σ_ref)^q. See
`REPRODUCIBILITY.md` for the supplementary campaigns.
