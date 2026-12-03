# Compare numerical instrumented campaign directly against the OFFICIAL solver.
# In particular, test exact m=2 and algebraically equivalent m=1,3 erosion.
using Test
using BiofilmRobinModel
include(joinpath(@__DIR__,"..","scripts","common","PaperCommon.jl"))
const TEST_PS=PSETS[:open]
@testset "paper campaign versus official run_case" begin
    common=(N=60,dt=0.005,Tfinal=7.0,Da=180.0,Ktilde=TEST_PS.Ktilde,
        Lambda=0.2,C_top_robin_Bi=3.0,A_top_bc=:robin,
        A_top_robin_Bi=1.1,A_step_time=6.0,A_step_value=0.041)
    for m in (1.0,2.0,3.0)
        basekd=kd_callback(1.0e4,TEST_PS)
        # run_case always multiplies k_d_law by L^2;
        # the adjustment below produces exactly k_d Lref^(2-m) L^m.
        adaptedkd=(t,L)->basekd(t,L)*(L / 0.8)^(m-2.0)
        _,_,official=run_case(;common...,k_d_law=adaptedkd,
                               write_output=false,outdir=nothing)
        mirrored=simulate(;common...,k_d_law=basekd,m_exp=m,L_ref=0.8)
        @test isapprox(official.L_final,mirrored.L_final;rtol=1e-10,atol=1e-11)
        @test isapprox(official.Phi_final,mirrored.Phi_final;rtol=1e-10,atol=1e-11)
        @test isapprox(official.Phi_tstart,mirrored.Phi_tstart;rtol=1e-10,atol=1e-11)
        @test isapprox(official.growth_integrated,mirrored.P;rtol=1e-10,atol=1e-11)
        @test isapprox(official.killing_integrated,mirrored.K;rtol=1e-10,atol=1e-11)
        @test isapprox(official.detachment_integrated,mirrored.D;rtol=1e-10,atol=1e-11)
        @test abs(mirrored.residual) < 1e-9
        @test abs(mirrored.L_residual) < 1e-9
    end
    _,_,fixed_official=run_case(;common...,fixed_thickness=true,
                                write_output=false,outdir=nothing)
    fixed_instrumented=simulate(;common...,fixed_thickness=true)
    @test isapprox(fixed_official.Phi_final,fixed_instrumented.Phi_final;rtol=1e-11)
    @test isapprox(fixed_official.R_final,fixed_instrumented.R_final;rtol=1e-11)
end

@testset "paper configuration: Stewart reconstruction and closures" begin
    ref = stewart_reference(180.0)
    @test isapprox(ref.L0_m, 93.2e-6; rtol=1e-3)
    @test isapprox(ref.Lambda, 3.217e-4; rtol=1e-3)
    @test isapprox(ref.kd_ratio, 0.0311; rtol=2e-3)
    @test isapprox(ref.Lc_m, 0.0746; rtol=1e-3)
    @test ref.Sc_C == 400.0 && ref.Ktilde == OPEN_PS.Ktilde
    # Both Biot numbers are scaled with D_C^b: eta is the external ratio (D_A^f/D_C^f)^(2/3).
    @test ref.eta ≈ (5.6e-10 / 2.5e-9)^(2/3)
    @test isapprox(stewart_reference(60.0).Lambda, 1.072e-4; rtol=1e-3)
    @test isapprox(stewart_reference(600.0).Lambda, 1.072e-3; rtol=1e-3)
    @test ST_F ≈ 0.2 / ST.Lambda && isapprox(ST.hours_per_unit, 2/3)
    ps = stewart_pset(ref)
    # Sc_C = 400 enters only through Sh ~ Sc^(1/3).
    @test bi_from_re(1.0e4, ps) ≈ (400 / 1000)^(1/3) * bi_from_re(1.0e4, OPEN_PS)
    # L_c changes the dimensional stress as L_c^-2 but cancels in the detachment law.
    @test clean_stress(1.0e5, ps) ≈ clean_stress(1.0e5, OPEN_PS) * (OPEN_PS.Lc_stress_m / ps.Lc_stress_m)^2
    @test flow_velocity(1.0e3, ps) ≈ 1.0e3 * 1.0e-6 / ref.Lc_m
    for Re in (1.0e3, 1.0e5, 1.0e6)
        k1 = kd_callback(Re, ps; sref=sigma_ref(ps; Re_ref=1.0e6))
        k2 = kd_callback(Re, OPEN_PS; sref=sigma_ref(OPEN_PS; Re_ref=1.0e6))
        @test k1(0.0, 0.8) ≈ k2(0.0, 0.8)
    end
    # Saturation limits the coefficient only: k_d <= k_d,max for sigma > sigma_ref.
    sat = kd_callback(1.0e3, MICRO_PS; kdmax=0.013)
    nosat = kd_callback(1.0e3, MICRO_PS; kdmax=0.013, saturate=false)
    @test sat(0.0, 5.0) == 0.013
    @test nosat(0.0, 5.0) > 0.013
    @test sat(0.0, 0.1) == nosat(0.0, 0.1)
end

@testset "resumable campaigns" begin
    dir = mktempdir()
    path = joinpath(dir, "jobs.csv")
    calls = Threads.Atomic{Int}(0)
    f(j) = (Threads.atomic_add!(calls, 1); [(j, 2.0 * j, "ok")])
    # A previous interrupted run stored job 2 only.
    open(path * ".partial", "w") do io
        println(io, repr(2.0), '\t', "2.0,4.0,ok")
    end
    rows = run_jobs(f, [1.0, 2.0, 3.0], path, ["job", "value", "tag"])
    @test calls[] == 2
    @test rows == [Any[1.0, 2.0, "ok"], Any[2.0, 4.0, "ok"], Any[3.0, 6.0, "ok"]]
    @test !isfile(path * ".partial")
    @test readlines(path) == ["job,value,tag", "1.0,2.0,ok", "2.0,4.0,ok", "3.0,6.0,ok"]
    # A completed campaign is reused; an extended job list runs only the new jobs.
    @test run_jobs(f, [1.0, 2.0, 3.0], path, ["job", "value", "tag"]) == rows
    @test calls[] == 2
    run_jobs(f, [1.0, 2.0, 3.0, 4.0], path, ["job", "value", "tag"])
    @test calls[] == 3
    # Stored floats round-trip exactly, so rows can be paired by their values.
    re = exp.(range(log(1.0e3), log(1.0e6), length = 7))
    back = run_jobs(r -> [(r, sqrt(r))], re, joinpath(dir, "exact.csv"), ["Re", "s"])
    @test [b[1] for b in back] == re
    @test [b[2] for b in back] == sqrt.(re)
end
