# Shared library for the paper results.
#
# `simulate` provides an instrumented time loop based on the
# `BiofilmRobinModel` step functions and adds diagnostics not exposed by run_case:
#   * histories of cumulative production P, killing K and live detachment D,
#     total recession volume E, clipping, and instantaneous rates;
#   * observables at several observation times from a single run started at t=0;
#   * first-hitting times of Phi(t)/Phi(t_start) <= eps (linear interpolation);
#   * profile snapshots;
#   * generalised detachment exponent m: E_m = k_d L_ref^2 (L/L_ref)^m.
# Equivalence with run_case is checked in test/test_campaign_equivalence.jl.
# The hydrodynamic closures (transfer, wall stress, detachment) used by all
# paper scripts are defined here; `run_jobs` provides resumable campaigns.

module PaperCampaign

using BiofilmRobinModel
using Printf
const BRM = BiofilmRobinModel

export simulate, PSETS, bi_from_re, kd_callback, sigma_ref, clean_stress,
       critical_A0, git_hash, write_csv, run_jobs, BASE

const BASE = (
    L0tilde = 0.8, N = 320, dt = 2.0e-4, Lambda = 0.2, Da_a = 0.0,
    beta_Ab = 0.2222222222222222, PiE0 = 21.0, kill_power = 1.0,
    gamma_kill = 0.8, live_frac0 = 0.6, tstart = 6.0, Tref = 30.0,
    A0_fig4 = 0.041, kdmax = 0.013, q = 0.5,
)

# ---------------------------------------------------------------------------
# Hydrodynamic parameter sets (values verbatim from result_3/result_4 scripts)
# ---------------------------------------------------------------------------
const PSETS = Dict(
    :open => (
        name = :open, Ktilde = 2.857142857142857, alpha_o = 1.1111111111111112,
        Sc_C = 1000.0, hb_over_lc = 1.25e-3, Da_values = [60.0, 180.0, 600.0],
        Re_lo = 3.0e4, Re_hi = 3.0e5,
        stress_model = :open_wall_shear, rho = 1000.0, nu = 1.0e-6,
        # Outer-flow length of the exploratory open set (Re -> U = Re nu / L_c).
        # The Stewart-informed reference replaces it by L0 / hb_over_lc (PaperCommon).
        Lc_stress_m = 1.0e-2, H_channel_m = NaN, C_square = NaN,
        clogging = false, chi_H = 0.0, phi_c_max = 0.0, phi_c_ref = 0.0,
        Re_ref = 1.0e6,     # stress normalisation reference (max of campaign)
        Re_fig3 = [1.0e3, 3.0e3, 1.0e4, 3.0e4, 1.0e5, 3.0e5, 1.0e6],
        Re_fig4 = [1.0e3, 3.0e3, 1.0e4, 3.0e4, 6.0e4, 1.0e5, 2.0e5, 3.0e5,
                   5.0e5, 7.0e5, 1.0e6],
    ),
    :micro => (
        name = :micro, Ktilde = 2.0, alpha_o = 3.3333333333333335,
        Sc_C = 1000.0, hb_over_lc = 0.10, Da_values = [6.0, 18.0, 60.0],
        Re_lo = 1.0e99, Re_hi = 1.0e100,
        stress_model = :confined_square_channel, rho = 1000.0, nu = 1.0e-6,
        Lc_stress_m = NaN, H_channel_m = 100.0e-6, C_square = 7.1,
        clogging = true, chi_H = 0.10, phi_c_max = 0.95, phi_c_ref = 0.20,
        Re_ref = 1.0e3,     # historical campaign maximum, now fixed explicitly
        Re_fig3 = [0.1, 0.3, 1.0, 3.0, 10.0, 30.0, 100.0, 300.0, 1000.0],
        Re_fig4 = [0.1, 0.3, 1.0, 3.0, 10.0, 30.0, 100.0, 300.0, 1000.0],
    ),
)

smoothstep(x) = x * x * (3.0 - 2.0 * x)
function transition_weight(Re, Re_lo, Re_hi)
    Re <= Re_lo && return 0.0
    Re >= Re_hi && return 1.0
    return smoothstep((log10(Re) - log10(Re_lo)) / (log10(Re_hi) - log10(Re_lo)))
end

function bi_from_re(Re::Float64, ps)
    Sh_lam = 0.664 * Re^(1 / 2) * ps.Sc_C^(1 / 3)
    Sh_turb = 0.037 * Re^(4 / 5) * ps.Sc_C^(1 / 3)
    chi = transition_weight(Re, ps.Re_lo, ps.Re_hi)
    Sh = (1.0 - chi) * Sh_lam + chi * Sh_turb
    return ps.alpha_o * ps.hb_over_lc * Sh
end

# Cf_turb = 0.074 Re^-1/5 (plate-averaged; used by result_4 script, consistent
# with the plate-averaged 1.328 Re^-1/2 laminar coefficient and the averaged
# Sherwood correlations). 0.0592 is the *local* coefficient.
function clean_stress(Re::Float64, ps; Cf_turb_coeff::Float64 = 0.074)
    if ps.stress_model === :confined_square_channel
        return ps.C_square * ps.rho * ps.nu^2 / ps.H_channel_m^2 * Re
    else
        Cf = (1 - transition_weight(Re, ps.Re_lo, ps.Re_hi)) * 1.328 / sqrt(Re) +
             transition_weight(Re, ps.Re_lo, ps.Re_hi) * Cf_turb_coeff / Re^(1 / 5)
        U = Re * ps.nu / ps.Lc_stress_m
        return 0.5 * ps.rho * U^2 * Cf
    end
end

amplification(L, ps; chi_H = ps.chi_H) =
    ps.clogging ? (1.0 - clamp(clamp(chi_H * L, 0.0, ps.phi_c_max), 0.0, 0.999999))^(-2) : 1.0

"Fixed stress normalisation: sigma0(Re_ref) (1 - phi_c_ref)^-2."
function sigma_ref(ps; Re_ref = ps.Re_ref, phi_c_ref = ps.phi_c_ref, Cf_turb_coeff = 0.074)
    amp = ps.clogging ? (1.0 - phi_c_ref)^(-2) : 1.0
    return clean_stress(Re_ref, ps; Cf_turb_coeff = Cf_turb_coeff) * amp
end

"""
    kd_callback(Re, ps; kdmax, q, sref, saturate=true)

Detachment coefficient k_d(t, L) = kdmax [min(1, sigma/sigma_ref)]^q, used in the
recession velocity E = k_d L^2 (or k_d L_ref^2 (L/L_ref)^m in `simulate`).
The saturation limits the coefficient only (k_d <= kdmax); the additional
thickness dependence of E is not limited. sigma depends on L only through the
clogging amplification of the confined set. Both stresses are evaluated with
the same parameter set, so the outer length L_c cancels in sigma/sigma_ref.
"""
function kd_callback(Re::Float64, ps; kdmax = BASE.kdmax, q = BASE.q,
                     sref = sigma_ref(ps), chi_H = ps.chi_H, saturate = true,
                     Cf_turb_coeff = 0.074)
    s0 = clean_stress(Re, ps; Cf_turb_coeff = Cf_turb_coeff)
    return function (t, L)
        r = s0 * amplification(L, ps; chi_H = chi_H) / sref
        r = saturate ? clamp(r, 0.0, 1.0) : max(r, 0.0)
        return kdmax * r^q
    end
end

# ---------------------------------------------------------------------------
# Instrumented driver
# ---------------------------------------------------------------------------
function push_hist!(H, t, L, phi, w, C, A, v, P, K, D, E, Dinert, rate, kd_now, clipB)
    push!(H[:t], t); push!(H[:L], L); push!(H[:Phi], L * BRM.weighted_sum(phi, w))
    push!(H[:P], P); push!(H[:K], K); push!(H[:D], D); push!(H[:E], E)
    push!(H[:Dinert], Dinert)
    push!(H[:Prate], rate[1]); push!(H[:Krate], rate[2]); push!(H[:Drate], rate[3])
    push!(H[:kd], kd_now)
    push!(H[:Cavg], BRM.weighted_sum(C, w)); push!(H[:Aavg], BRM.weighted_sum(A, w))
    push!(H[:vtop], v[end]); push!(H[:clipB], clipB)
    return nothing
end

"""
    simulate(; kwargs...)

Same defaults and numerical scheme as `run_case`. Extra keywords:
`T_obs` (observation times), `eps_hit` (reduction thresholds), `snap_times`,
`m_exp` and `L_ref` (detachment law E = k_d L_ref^2 (L/L_ref)^m; m=2
reproduces k_d L^2 for any L_ref), `hist_every` (history stride in steps).
"""
function simulate(;
    L0tilde = BASE.L0tilde, N = BASE.N, Tfinal = BASE.Tref, dt = BASE.dt,
    Lambda = BASE.Lambda, Da = 180.0, Da_a = BASE.Da_a, beta_Ab = BASE.beta_Ab,
    Ktilde = 2.857142857142857, PiE0 = BASE.PiE0, kill_power = BASE.kill_power,
    gamma_kill = BASE.gamma_kill, live_frac0 = BASE.live_frac0,
    k_d = 0.0, k_d_law = nothing, Lmin = 1.0e-4, C_init = 0.0, A_init = 0.0,
    C_top_bc = :robin, C_top = 1.0, C_top_robin_Bi = 3.0, C_top_robin_ref = 1.0,
    A_top_bc = :robin, A_top = 0.0, A_top_robin_Bi = 3.0,
    A_step_time = BASE.tstart, A_step_value = 0.041, A_stop_time = Inf,
    fixed_thickness = false, m_exp = 2.0, L_ref = L0tilde,
    T_obs = Float64[], eps_hit = Float64[], snap_times = Float64[],
    hist_every = 500, track_hit = !isempty(eps_hit),
)
    grid = BRM.make_reference_grid(N)
    w = grid.weights
    L = L0tilde
    C = fill(C_init, N); A = fill(A_init, N); phi = fill(live_frac0, N)
    e = zeros(N); v = zeros(N); RC = zeros(N); RA = zeros(N)
    work = BRM.TransportWorkspace(N)

    Phi_initial = L * BRM.weighted_sum(phi, w)
    Phi_tstart = NaN
    P = 0.0; K = 0.0; D = 0.0; E = 0.0; Dinert = 0.0
    clipB = 0.0; clipS = 0.0
    phimax = maximum(phi); phimin = minimum(phi)
    t = 0.0; istep = 0
    Tobs = sort(collect(Float64, T_obs)); iobs = 1
    obs = NamedTuple[]
    snaps = Dict{Float64,Any}(); isnap = 1; snapT = sort(collect(Float64, snap_times))
    hit = fill(NaN, length(eps_hit))
    prevR = NaN; prevt = NaN
    H = Dict(k => Float64[] for k in (:t, :L, :Phi, :P, :K, :D, :E, :Dinert,
        :Prate, :Krate, :Drate, :kd, :Cavg, :Aavg, :vtop, :clipB))
    rate = (0.0, 0.0, 0.0)
    kd_now = 0.0

    push_hist!(H, t, L, phi, w, C, A, v, P, K, D, E, Dinert, rate, kd_now, clipB)

    while t < Tfinal - 1e-14
        istep += 1
        step = min(dt, Tfinal - t)
        tnew = t + step

        BRM.monod!(e, C, Ktilde)
        if fixed_thickness
            fill!(v, 0.0)
        else
            BRM.compute_growth_velocity!(v, e, phi, Lambda, L, grid.dxi)
        end
        kd_now = fixed_thickness ? 0.0 :
            (k_d_law === nothing ? k_d : Float64(k_d_law(t, L)))
        detachment_velocity = m_exp == 2.0 ? kd_now * L^2 :
            kd_now * L_ref^2 * (L / L_ref)^m_exp
        Ldot = fixed_thickness ? 0.0 : v[end] - detachment_velocity
        Lnew = fixed_thickness ? L : max(L + step * Ldot, Lmin)
        Ldot = (Lnew - L) / step

        @inbounds for i in 1:N
            RC[i] = -Da * e[i] * phi[i]
            RA[i] = -Da_a * A[i] * phi[i]
        end
        nutrient_ref = C_top_bc === :robin ? C_top_robin_ref : C_top
        clipS += BRM.step_solute_ale!(C, grid, work, L, Lnew, Ldot,
            step, 1.0, RC, C_top_bc, nutrient_ref, C_top_robin_Bi)
        antibiotic_ref = (tnew >= A_step_time && tnew < A_stop_time) ? A_step_value : A_top
        clipS += BRM.step_solute_ale!(A, grid, work, L, Lnew, Ldot,
            step, beta_Ab, RA, A_top_bc, antibiotic_ref, A_top_robin_Bi)

        phiN_old = phi[N]
        growth, killing, detached, clipped = BRM.step_biomass_ale!(phi, e, A, v,
            grid, work, L, Lnew, Ldot, step, Lambda, PiE0, kill_power, gamma_kill)
        P += step * growth; K += step * killing; D += step * detached
        recession = v[N] - Ldot              # = E_m except when Lmin is active
        E += step * recession
        Dinert += step * recession * (1.0 - phiN_old)
        clipB += clipped
        rate = (growth, killing, detached)

        L = Lnew; t = tnew
        phimax = max(phimax, maximum(phi)); phimin = min(phimin, minimum(phi))
        if isnan(Phi_tstart) && t >= A_step_time
            Phi_tstart = L * BRM.weighted_sum(phi, w)
        end
        if track_hit && !isnan(Phi_tstart)
            R = L * BRM.weighted_sum(phi, w) / max(Phi_tstart, 1e-12)
            for j in eachindex(eps_hit)
                if isnan(hit[j]) && R <= eps_hit[j]
                    hit[j] = isnan(prevR) ? t : prevt + (eps_hit[j] - prevR) * (t - prevt) / (R - prevR)
                end
            end
            prevR = R; prevt = t
        end
        # Observations are taken at the first step within dt/2 of the requested
        # time, so they do not depend on the integration horizon (t accumulates
        # rounding error over millions of steps).
        while iobs <= length(Tobs) && t >= Tobs[iobs] - 0.5 * dt
            Phi = L * BRM.weighted_sum(phi, w)
            push!(obs, (T = Tobs[iobs], t_actual = t, L = L, Phi = Phi,
                R_post = Phi / max(Phi_tstart, 1e-12), B_tot = Phi / Phi_initial,
                G = L / L0tilde, P = P, K = K, D = D, E = E, Dinert = Dinert,
                clipB = clipB, kd = kd_now))
            iobs += 1
        end
        while isnap <= length(snapT) && t >= snapT[isnap] - 0.5 * dt
            ee = similar(e); BRM.monod!(ee, C, Ktilde)
            vv = zeros(N)
            fixed_thickness || BRM.compute_growth_velocity!(vv, ee, phi, Lambda, L, grid.dxi)
            snaps[snapT[isnap]] = (t = t, z = grid.xi .* L, C = copy(C), A = copy(A),
                phi = copy(phi), e = ee, v = vv)
            isnap += 1
        end
        if istep % hist_every == 0 || t >= Tfinal - 1e-14
            push_hist!(H, t, L, phi, w, C, A, v, P, K, D, E, Dinert, rate, kd_now, clipB)
        end
    end

    Phi_final = L * BRM.weighted_sum(phi, w)
    residual = Phi_final - Phi_initial - (P - K - D + clipB)
    L_residual = (L - L0tilde) - (fixed_thickness ? 0.0 : (P - E))
    return (
        L_final = L, Phi_final = Phi_final, Phi_initial = Phi_initial,
        Phi_tstart = Phi_tstart, R_final = Phi_final / max(Phi_tstart, 1e-12),
        B_tot = Phi_final / Phi_initial, G_final = L / L0tilde,
        P = P, K = K, D = D, E = E, Dinert = Dinert, clipped_biomass = clipB,
        clipped_solute = clipS, residual = residual, L_residual = L_residual,
        phi_max = phimax, phi_min = phimin, obs = obs, hit = hit,
        hist = H, snaps = snaps, C_final = C, A_final = A, phi_final = phi,
        z = grid.xi .* L,
    )
end

# ---------------------------------------------------------------------------
# Threshold search: R(T; A0) = 1
# ---------------------------------------------------------------------------
"""
    critical_A0(Rfun; A_hi0, ...)

`Rfun(A0)` returns R_post(T). Strategy: evaluate A0 = 0 (if R(0) < 1 the
biofilm declines without antibiotic -> status `no_growth_at_zero`), then
expand A_hi geometrically until R(A_hi) < 1 (else `no_root_in_range`), then
Illinois false position to |R-1| < rtol and relative bracket width < atol.
Monotonicity is checked on all evaluated points.
"""
function critical_A0(Rfun; A_hi0 = 0.06, A_max = 2.0, rtol = 1e-7, xtol = 1e-6, maxit = 40)
    evals = Tuple{Float64,Float64}[]
    f(a) = (r = Rfun(a); push!(evals, (a, r)); r - 1.0)
    flo = f(0.0); lo = 0.0
    if flo < 0
        return (A0crit = NaN, status = "no_growth_at_zero", residual = flo,
                Alo = 0.0, Ahi = 0.0, nevals = length(evals), monotone = true, evals = evals)
    end
    hi = A_hi0; fhi = f(hi)
    while fhi > 0 && hi < A_max
        lo, flo = hi, fhi
        hi *= 2.0; fhi = f(hi)
    end
    if fhi > 0
        return (A0crit = NaN, status = "no_root_in_range", residual = fhi,
                Alo = lo, Ahi = hi, nevals = length(evals), monotone = true, evals = evals)
    end
    side = 0; x = lo; fx = flo
    for _ in 1:maxit
        x = (lo * fhi - hi * flo) / (fhi - flo)
        fx = f(x)
        if abs(fx) < rtol || (hi - lo) < xtol * max(x, 1e-12)
            break
        end
        if fx > 0
            lo, flo = x, fx
            side == -1 && (fhi /= 2); side = -1
        else
            hi, fhi = x, fx
            side == +1 && (flo /= 2); side = +1
        end
    end
    s = sort(evals; by = first)
    mono = all(s[i+1][2] <= s[i][2] + 1e-12 for i in 1:length(s)-1)
    return (A0crit = x, status = abs(fx) < 1e-4 ? "root" : "root_loose",
            residual = fx, Alo = lo, Ahi = hi, nevals = length(evals),
            monotone = mono, evals = evals)
end

# ---------------------------------------------------------------------------
# Utilities
# ---------------------------------------------------------------------------
function git_hash()
    repo = normpath(joinpath(@__DIR__, "..", ".."))
    h = try readchomp(`git -C $repo rev-parse --short HEAD`) catch; "unknown" end
    dirty = try !isempty(readchomp(`git -C $repo status --porcelain -- src`)) catch; true end
    return dirty ? h * "-srcdirty" : h
end

csv_line(r) = join([x isa AbstractFloat ? @sprintf("%.12g", x) : string(x) for x in r], ",")

function write_csv(path, header::Vector{String}, rows)
    mkpath(dirname(path))
    open(path, "w") do io
        println(io, join(header, ","))
        for r in rows
            println(io, csv_line(r))
        end
    end
    return path
end

exact_line(r) = join([x isa AbstractFloat ? repr(Float64(x)) : string(x) for x in r], ",")
parse_field(s) = (x = tryparse(Float64, s); x === nothing ? String(s) : x)

"""
    run_jobs(f, jobs, path, header)

Threaded campaign with progressive saving. `f(job)` returns a vector of rows.
Each finished job is appended to `path * ".partial"` together with its key
`repr(job)`; rerunning the script skips the jobs already stored there.
The final CSV `path` is written only when every job is complete (in job order);
the job log is then kept as `path * ".jobs"` and the partial file removed, so a
completed campaign is reused, not recomputed, when the script is run again
(delete the study folder to force recomputation). Floats are stored with
shortest round-trip precision and the rows are parsed back from the stored
text, so resumed and uninterrupted runs give identical output.
"""
function run_jobs(f, jobs, path::String, header::Vector{String})
    jobs = vec(collect(jobs))
    mkpath(dirname(path))
    partial, joblog = path * ".partial", path * ".jobs"
    done = Dict{String,Vector{String}}()
    for file in (joblog, partial)
        isfile(file) || continue
        stored = Dict{String,Vector{String}}()
        for line in eachline(file)
            key, row = split(line, '\t'; limit = 2)
            push!(get!(stored, key, String[]), row)
        end
        merge!(done, stored)
    end
    keys_ = [repr(j) for j in jobs]
    todo = [i for i in eachindex(jobs) if !haskey(done, keys_[i])]
    println(basename(path), ": ", length(jobs) - length(todo), " of ", length(jobs),
            " jobs already stored, ", length(todo), " to run")
    flush(stdout)
    lk = ReentrantLock()
    open(partial, "a") do io
        Threads.@threads :dynamic for i in todo
            local job_lines = [exact_line(r) for r in f(jobs[i])]
            lock(lk) do
                for l in job_lines
                    println(io, keys_[i], '\t', l)
                end
                flush(io)
                done[keys_[i]] = job_lines
            end
        end
    end
    all_lines = reduce(vcat, [done[k] for k in keys_]; init = String[])
    open(path, "w") do io
        println(io, join(header, ","))
        foreach(l -> println(io, l), all_lines)
    end
    open(joblog, "w") do io
        for k in keys_, l in done[k]
            println(io, k, '\t', l)
        end
    end
    rm(partial)
    return [parse_field.(split(l, ",")) for l in all_lines]
end

end # module
