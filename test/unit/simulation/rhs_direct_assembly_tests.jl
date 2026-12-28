using Test
using SpaceAGORA
include(joinpath(@__DIR__, "..", "..", "helpers", "withenv_plan.jl"))
using SpaceAGORA.SimulationModel
using ComponentArrays

const RHSDA_SE = SpaceAGORA.SimulationEngine

function _rhs_direct_assembly_config(; n_sats::Int=3, effectors::Tuple=(InverseSquaredGravityModel(),),
                                     orientation_sim::Bool=false, planet=Earth(),
                                     density_model=NoAtmosphereModel())
    spacecraft = SpacecraftModel[]
    for i in 1:n_sats
        root = Link(root=true, m=500.0, ref_area=12.0)
        ic = InitialCondition(
            ra=planet.Rp_e + 550_000.0 + 100.0 * i,
            rp=planet.Rp_e + 550_000.0 + 100.0 * i,
            i=53.0,
            ω=0.0,
            Ω=10.0,
            ν=360.0 * (i - 1) / n_sats,
        )
        push!(
            spacecraft,
            SpacecraftModel(
                Joint[],
                [root],
                root,
                true,
                500.0,
                0.0,
                root.inertia,
                0,
                0,
                ic,
                i,
            ),
        )
    end
    return SimulationConfiguration(
        simulation_settings=SimulationSettings(
            results=false,
            verbose=false,
            generate_plots=false,
            normalize=false,
            save_csv=false,
        ),
        mission_configuration=MissionConfiguration(
            mission_type=MissionTime,
            keplerian=true,
            number_of_orbits=1,
            mission_time=120.0,
            orientation_sim=orientation_sim,
            num_steps_to_save=20,
        ),
        environment_model=EnvironmentModel(
            planet=planet,
            EI=300.0,
            density_model=density_model,
            thermal_model=MaxwellianHeat(thermal_accomodation_factor=1.0, planet=planet),
            topography=false,
            wind=false,
            ephemerides_model=SimpleEphemeridesModel(),
        ),
        dynamics_model=DynamicsModel(spacecraft, effectors),
        guidance_model=GuidanceModel(guidance_effectors=(), guidance_rates=Float64[]),
        navigation_model=NavigationModel(navigation_effectors=(), navigation_rates=Float64[]),
        control_model=ControlModel(control_effectors=(), control_rates=Float64[]),
        initial_time=InitialTime(year=2020, month=1, day=1, hour=0, minute=0, second=0.0),
        integration_tolerances=IntegrationTolerances(
            reltol_orbit=1e-9,
            abstol_orbit=1e-9,
            dt_max_orbit=2.0,
        ),
    )
end

# Explicit axes can retain the same property names while changing storage order.
function _rhs_direct_assembly_reaxis(u; pos=1:3, vel=4:6, mass=7, heat_loads=8:8)
    n_sats = length(u.sc)
    stride = length(ComponentArrays.getdata(u.sc[1]))
    fields = (pos=pos, vel=vel, mass=mass, heat_loads=heat_loads)
    axis = ComponentArrays.Axis(sc=ComponentArrays.ViewAxis(
        1:length(u), ComponentArrays.PartitionedAxis(stride, fields)))
    return ComponentArray(copy(ComponentArrays.getdata(u)), axis)
end

@testset "RHS direct layout probe rejects noncanonical field offsets" begin
    u = RHSDA_SE.build_initial_conditions(_rhs_direct_assembly_config(n_sats=3))
    du = zero(u)
    @test RHSDA_SE._probe_rhs_final_assembly_direct_stride(u.sc, du.sc, u, du) == 8
    for bad in (
        _rhs_direct_assembly_reaxis(u; pos=4:6, vel=1:3),
        _rhs_direct_assembly_reaxis(u; mass=8, heat_loads=7:7),
        _rhs_direct_assembly_reaxis(u; pos=1:2:5, vel=2:2:6),
    )
        @test propertynames(bad.sc[1]) == propertynames(u.sc[1])
        @test RHSDA_SE._probe_rhs_final_assembly_direct_stride(bad.sc, du.sc, bad, du) == 0
        @test RHSDA_SE._probe_rhs_final_assembly_direct_stride(u.sc, bad.sc, u, bad) == 0
    end

    # First/last starts and total length can agree with stride 8 even when the
    # two intermediate satellites have different body counts (2 and 0).
    # Construct the child views directly to exercise that probe boundary.
    four = RHSDA_SE.build_initial_conditions(_rhs_direct_assembly_config(n_sats=4))
    four_du = zero(four)
    child_views = ComponentVector[]
    for (start, n_heat) in ((1, 1), (9, 2), (18, 0), (25, 1))
        width = 7 + n_heat
        push!(child_views, ComponentArray(
            view(ComponentArrays.getdata(four), start:(start + width - 1)),
            ComponentArrays.Axis(pos=1:3, vel=4:6, mass=7, heat_loads=8:width)))
    end
    @test RHSDA_SE._probe_rhs_final_assembly_direct_stride(
        child_views, four_du.sc, four, four_du) == 0
end

@testset "RHS direct layout cache follows both state and derivative layouts" begin
    args = _rhs_direct_assembly_config(n_sats=3)
    u = RHSDA_SE.build_initial_conditions(args)
    du = zero(u)
    p = ODEParams(n_sats=3, args=args)
    env = withenv_plan("SPACEAGORA_RHS_FINAL_ASSEMBLY_DIRECT_LAYOUT" => "1") do
        RHSDA_SE._snapshot_rhs_plan_env_config()
    end
    totals = ones(Float64, 6, 3)
    assign!(out, state) = RHSDA_SE._try_assign_flat_translational_rhs_direct_layout!(
        out, state, p, totals, env, :full, 1)

    @test assign!(du, u)
    @test assign!(zero(u), copy(u)) # Same axes with fresh backing buffers.
    bad = _rhs_direct_assembly_reaxis(u; pos=4:6, vel=1:3)
    fill!(du, 123.0)
    @test !assign!(du, bad)
    @test all(==(123.0), ComponentArrays.getdata(du))
    @test assign!(du, u) # A cached rejection must not disable a valid layout.
    fill!(bad, 456.0)
    @test !assign!(bad, u)
    @test all(==(456.0), ComponentArrays.getdata(bad))
    @test assign!(du, u)

    # Array storage and its length are also part of the cache boundary.
    storage = zeros(Float64, 2 * length(u))
    strided = ComponentArray(view(storage, 1:2:length(storage)), ComponentArrays.getaxes(u))
    @test !assign!(strided, u)
    @test all(iszero, storage)
    @test assign!(du, u)
    shorter = copy(u)
    resize!(ComponentArrays.getdata(shorter), length(shorter) - 1)
    @test !assign!(du, shorter)
    @test assign!(du, u)
end

@testset "RHS direct final assembly matches the generic translational assembly" begin
    args = _rhs_direct_assembly_config(n_sats=3)
    u = RHSDA_SE.build_initial_conditions(args)
    p = ODEParams(n_sats=3, args=args)
    p.is_active[2] = false
    totals = reshape(collect(1.0:18.0), 6, 3)
    env = withenv_plan("SPACEAGORA_RHS_FINAL_ASSEMBLY_DIRECT_LAYOUT" => "1") do
        RHSDA_SE._snapshot_rhs_plan_env_config()
    end
    for kind in (:full, :explicit, :slow), mass in (500.0, 0.0, eps(Float64), NaN, Inf, -500.0)
        u.sc[1].mass = mass
        direct = fill!(zero(u), 99.0)
        generic = fill!(zero(u), 99.0)
        for i in eachindex(p.is_active)
            if !p.is_active[i]
                generic.sc[i] .= 0.0
                continue
            end
            forces = view(totals, 1:3, i)
            if kind == :slow
                SpaceAGORA.SimulationModel.DynamicsTranslational.assign_slow_translational_rhs!(generic.sc[i], u.sc[i], forces)
            else
                SpaceAGORA.SimulationModel.DynamicsTranslational.assign_full_translational_rhs!(generic.sc[i], u.sc[i], forces, 0.0)
            end
            generic.sc[i].heat_loads .= 0.0
        end
        @test RHSDA_SE._try_assign_flat_translational_rhs_direct_layout!(
            direct, u, p, totals, env, kind, 2)
        @test isequal(ComponentArrays.getdata(direct), ComponentArrays.getdata(generic))
    end
end

@testset "Flat RHS preserves derivatives when direct assembly is enabled or declined" begin
    args = _rhs_direct_assembly_config(n_sats=3)
    canonical = RHSDA_SE.build_initial_conditions(args)
    noncanonical = _rhs_direct_assembly_reaxis(canonical; pos=4:6, vel=1:3)
    plan = (
        mode=:flat_constellation_effector_queue, allotment=1, scheduler=:static,
        dominant_axis=:effector, policy_applied=false,
        effector_decision=(use_threads=false, allotment=1, mode=:off, policy_applied=false),
    )
    for u in (canonical, noncanonical), kind in (:full, :explicit, :slow)
        outputs = ComponentVector[]
        for enabled in (false, true)
            p = ODEParams(n_sats=3, args=args)
            p.is_active[2] = false
            p.shared_buffers.rhs_env_config[] = withenv_plan(
                "SPACEAGORA_RHS_FINAL_ASSEMBLY_DIRECT_LAYOUT" => (enabled ? "1" : "0"),
            ) do
                RHSDA_SE._snapshot_rhs_plan_env_config()
            end
            du = fill!(zero(u), 99.0)
            RHSDA_SE._spacecraft_dynamics_flat_constellation_effector_queue!(
                du, u, p, 0.0, plan; rhs_kind=kind,
                partition=kind == :explicit ? :explicit : nothing,
            )
            expected_status = !enabled ? Int8(0) : (u === canonical ? Int8(1) : Int8(-1))
            @test p.shared_buffers.rhs_final_assembly_direct_layout_status[] == expected_status
            @test all(iszero, ComponentArrays.getdata(du.sc[2]))
            push!(outputs, du)
        end
        @test isequal(ComponentArrays.getdata(outputs[1]), ComponentArrays.getdata(outputs[2]))
    end
end

@testset "RHS direct final assembly writes translational derivatives" begin
    args = _rhs_direct_assembly_config(n_sats=3)
    u = RHSDA_SE.build_initial_conditions(args)
    du = zero(u)
    p = ODEParams(n_sats=3, args=args)
    p.is_active[2] = false

    totals = zeros(Float64, 6, 3)
    totals[1:3, 1] .= (6.0, -9.0, 12.0)
    totals[1:3, 2] .= (10.0, 20.0, 30.0)
    totals[1:3, 3] .= (-15.0, 18.0, -21.0)

    env = withenv_plan("SPACEAGORA_RHS_FINAL_ASSEMBLY_DIRECT_LAYOUT" => "1") do
        RHSDA_SE._snapshot_rhs_plan_env_config()
    end
    @test env.final_assembly_direct_layout
    @test RHSDA_SE._try_assign_flat_translational_rhs_direct_layout!(
        du,
        u,
        p,
        totals,
        env,
        :full,
        2,
    )

    for sat_idx in (1, 3)
        @test collect(du.sc[sat_idx].pos) == collect(u.sc[sat_idx].vel)
        @test collect(du.sc[sat_idx].vel) ≈ collect(totals[1:3, sat_idx]) ./ u.sc[sat_idx].mass
        @test du.sc[sat_idx].mass == 0.0
        @test all(iszero, du.sc[sat_idx].heat_loads)
    end
    @test all(iszero, ComponentArrays.getdata(du.sc[2]))
end

@testset "RHS direct final assembly declines unsupported cases" begin
    args = _rhs_direct_assembly_config(n_sats=2)
    u = RHSDA_SE.build_initial_conditions(args)
    du = zero(u)
    p = ODEParams(n_sats=2, args=args)
    totals = zeros(Float64, 6, 2)

    disabled = withenv_plan("SPACEAGORA_RHS_FINAL_ASSEMBLY_DIRECT_LAYOUT" => "0") do
        RHSDA_SE._snapshot_rhs_plan_env_config()
    end
    @test !RHSDA_SE._try_assign_flat_translational_rhs_direct_layout!(
        du,
        u,
        p,
        totals,
        disabled,
        :full,
        1,
    )

    enabled = withenv_plan("SPACEAGORA_RHS_FINAL_ASSEMBLY_DIRECT_LAYOUT" => "1") do
        RHSDA_SE._snapshot_rhs_plan_env_config()
    end
    @test !RHSDA_SE._try_assign_flat_translational_rhs_direct_layout!(
        du,
        u,
        p,
        totals,
        enabled,
        :implicit,
        1,
    )
end

# The harmonics-only flat route fuses the harmonics pre-pass, the reduction and
# the final assembly into one parallel region (each worker finishes the
# spacecraft range its slice covers). It must write exactly what the unfused
# composition writes -- pre-pass and reduction, then every spacecraft assembled
# from the totals -- for both assemblies and both pre-pass dispatches (persistent
# pool, spin barrier), with inactive spacecraft at the ends and in the gaps
# between slices.
@testset "Fused harmonics RHS matches the unfused route bit for bit" begin
    planet = Earth()
    gravity_file = joinpath(normpath(joinpath(@__DIR__, "..", "..", "..")),
        "data", "planets", "gravity", "EarthGGM05C.csv")
    model = GravitationalHarmonicsModel(20, 20, gravity_file, planet)
    n = 37
    args = _rhs_direct_assembly_config(n_sats=n, effectors=(model,))
    u = RHSDA_SE.build_initial_conditions(args)
    plan = (
        mode=:flat_constellation_effector_queue, allotment=max(2, Threads.nthreads()),
        scheduler=:static, dominant_axis=:flat_effector, policy_applied=false,
        effector_decision=(use_threads=false, allotment=1, mode=:off, policy_applied=false),
    )
    PP = SpaceAGORA.SimulationModel.ParallelPolicy
    for spin in (false, true), direct in (false, true), inactive in (Int[], [1, 2, 9, 10, 11, 36, 37], [5])
        fresh_p() = begin
            p = ODEParams(n_sats=n, args=args)
            p.is_active .= true
            p.is_active[inactive] .= false
            p.shared_buffers.rhs_env_config[] = withenv_plan(
                "SPACEAGORA_RHS_FINAL_ASSEMBLY_DIRECT_LAYOUT" => (direct ? "1" : "0"),
                "SPACEAGORA_HARMONICS_BATCH_SPIN_BARRIER" => (spin ? "1" : "0"),
            ) do
                RHSDA_SE._snapshot_rhs_plan_env_config()
            end
            p
        end
        p_fused = fresh_p()
        fused = fill!(zero(u), 99.0)
        RHSDA_SE._spacecraft_dynamics_flat_constellation_effector_queue!(
            fused, u, p_fused, 30.0, plan; rhs_kind=:full)

        p_ref = fresh_p()
        ref = fill!(zero(u), 99.0)
        RHSDA_SE._accumulate_dynamic_effectors_flat_batch!(u.sc, p_ref, 30.0, (model,), plan)
        totals = p_ref.shared_buffers.rhs_flat_effector_totals[]
        env = p_ref.shared_buffers.rhs_env_config[]
        stride = RHSDA_SE._flat_translational_direct_layout_stride(ref, u, p_ref, env, :full)
        @test (stride > 0) == direct
        for i in 1:n
            RHSDA_SE._assemble_flat_satellite!(
                ref.sc, u.sc, ComponentArrays.getdata(ref), ComponentArrays.getdata(u),
                p_ref, 30.0, totals, args.dynamics_model.spacecraft,
                p_ref.shared_buffers.debug_control[], stride, :full, i)
        end
        @test !any(==(99.0), ComponentArrays.getdata(fused))
        @test isequal(ComponentArrays.getdata(fused), ComponentArrays.getdata(ref))
        @test isequal(p_fused.shared_buffers.rhs_flat_effector_totals[][:, 1:n], totals[:, 1:n])
    end
    # Stop the spin-barrier workers so they do not hold threads for later tests.
    PP._destroy_persistent_foreach_scope!(PP._active_policy_scope_id())
end

# A harmonics-only stack opens exactly one region per call, the harmonics batch,
# and the fused finish must not make the RHS share a boxed variable between
# workers: a closure that assigned a name the unfused branch also assigns
# (`totals`) turned the totals matrix into an untyped `Core.Box` read by every
# worker, which measured 1.5x to 2x slower on 4096-spacecraft vacuum rows.
@testset "Fused harmonics RHS opens one region and boxes nothing" begin
    planet = Earth()
    gravity_file = joinpath(normpath(joinpath(@__DIR__, "..", "..", "..")),
        "data", "planets", "gravity", "EarthGGM05C.csv")
    model = GravitationalHarmonicsModel(6, 6, gravity_file, planet)
    n = 16
    args = _rhs_direct_assembly_config(n_sats=n, effectors=(model,))
    u = RHSDA_SE.build_initial_conditions(args)
    plan = (
        mode=:flat_constellation_effector_queue, allotment=max(2, Threads.nthreads()),
        scheduler=:static, dominant_axis=:flat_effector, policy_applied=false,
        effector_decision=(use_threads=false, allotment=1, mode=:off, policy_applied=false),
    )
    p = ODEParams(n_sats=n, args=args)
    p.is_active .= true
    p.shared_buffers.rhs_region_tuning[] = true
    RHSDA_SE._spacecraft_dynamics_flat_constellation_effector_queue!(
        fill!(zero(u), 99.0), u, p, 30.0, plan; rhs_kind=:full)
    opened = collect(keys(p.shared_buffers.rhs_region_tuners))
    @test length(opened) == 1 && only(opened) in (:rhs_harmonics_batch, :rhs_harmonics_batch_spin)

    # The keyword method's body lives in a separate function.
    body = Base.bodyfunction(only(methods(RHSDA_SE._spacecraft_dynamics_flat_constellation_effector_queue!)))
    @test !any(ci -> any(st -> occursin("Core.Box", string(st)), ci.code), code_lowered(body))
    SpaceAGORA.SimulationModel.ParallelPolicy._destroy_persistent_foreach_scope!(
        SpaceAGORA.SimulationModel.ParallelPolicy._active_policy_scope_id())
end

# The same holds when the last pre-pass is not alone: drag, SRP and third-body
# forces feed the fused harmonics region, and with no harmonics model the aero
# pre-pass carries the finish. The reference composes the unfused pieces (both
# prefills, the pre-passes with their own reduction region, then every
# spacecraft assembled) and the fused call must also open neither the
# reduction nor the assembly region.
@testset "Fused RHS with drag, SRP and third body matches the unfused route bit for bit" begin
    repo = normpath(joinpath(@__DIR__, "..", "..", ".."))
    spice = joinpath(repo, "data/GRAMSuite.jl/GRAM Suite 2.0", "SPICE")
    planet = Earth("", spice)
    gravity_file = joinpath(repo, "data", "planets", "gravity", "EarthGGM05C.csv")
    harmonics = GravitationalHarmonicsModel(6, 6, gravity_file, planet)
    drag_srp_nbody = (
        AerodynamicCoefficientfM(),
        SolarRadiationPressureModel(1.2, 12.0; direct=true, albedo=true, ir=true),
        NBodyGravityModel(["Sun", "Moon"], "Earth", spice),
    )
    n = 37
    t = 30.0
    PP = SpaceAGORA.SimulationModel.ParallelPolicy
    for (label, effectors, region) in (
        ("drag + SRP + third body + harmonics", (drag_srp_nbody..., harmonics), :rhs_harmonics_batch_spin),
        ("drag + SRP + third body", drag_srp_nbody, :rhs_aero_batch),
    )
        args = _rhs_direct_assembly_config(n_sats=n, effectors=effectors, planet=planet,
            density_model=ExponentialAtmosphereModel(planet))
        u = RHSDA_SE.build_initial_conditions(args)
        plan = (
            mode=:flat_constellation_effector_queue, allotment=max(2, Threads.nthreads()),
            scheduler=:static, dominant_axis=:flat_effector, policy_applied=false,
            effector_decision=(use_threads=false, allotment=1, mode=:off, policy_applied=false),
        )
        for direct in (false, true), inactive in (Int[], [1, 2, 9, 10, 11, 36, 37])
            fresh_p() = begin
                p = ODEParams(n_sats=n, args=args)
                # The drag pre-pass writes per-spacecraft caches from its workers;
                # unsized, it resizes them concurrently (run_simulation sizes them).
                RHSDA_SE._initialize_save_cache_buffers!(p)
                p.is_active .= true
                p.is_active[inactive] .= false
                p.shared_buffers.rhs_env_config[] = withenv_plan(
                    "SPACEAGORA_RHS_FINAL_ASSEMBLY_DIRECT_LAYOUT" => (direct ? "1" : "0"),
                    "SPACEAGORA_HARMONICS_BATCH_SPIN_BARRIER" => "1",
                ) do
                    RHSDA_SE._snapshot_rhs_plan_env_config()
                end
                p
            end
            p_fused = fresh_p()
            p_fused.shared_buffers.rhs_region_tuning[] = true
            fused = fill!(zero(u), 99.0)
            RHSDA_SE._spacecraft_dynamics_flat_constellation_effector_queue!(
                fused, u, p_fused, t, plan; rhs_kind=:full)
            opened = keys(p_fused.shared_buffers.rhs_region_tuners)
            @test region in opened
            @test !(:rhs_flat_reduce in opened) && !(:rhs_assembly in opened) && !(:rhs_assembly_direct in opened)

            p_ref = fresh_p()
            ref = fill!(zero(u), 99.0)
            RHSDA_SE._prefill_shared_body_samples!(p_ref, t, u.sc, effectors)
            RHSDA_SE._prefill_environment_samples!(p_ref, t, u.sc; atmosphere=true)
            p_ref.shared_buffers.rhs_planet_frame_prefilled[] = true
            p_ref.shared_buffers.rhs_atmosphere_prefilled[] = true
            RHSDA_SE._accumulate_dynamic_effectors_flat_batch!(u.sc, p_ref, t, effectors, plan)
            totals = p_ref.shared_buffers.rhs_flat_effector_totals[]
            stride = RHSDA_SE._flat_translational_direct_layout_stride(
                ref, u, p_ref, p_ref.shared_buffers.rhs_env_config[], :full)
            # Drag stacks compute heat rates, so the direct layout declines
            # them even when it is requested; both sides take the generic assembly.
            @test stride == 0
            for i in 1:n
                RHSDA_SE._assemble_flat_satellite!(
                    ref.sc, u.sc, ComponentArrays.getdata(ref), ComponentArrays.getdata(u),
                    p_ref, t, totals, args.dynamics_model.spacecraft,
                    p_ref.shared_buffers.debug_control[], stride, :full, i)
            end
            @test !any(==(99.0), ComponentArrays.getdata(fused))
            @test isequal(ComponentArrays.getdata(fused), ComponentArrays.getdata(ref))
            @test isequal(p_fused.shared_buffers.rhs_flat_effector_totals[][:, 1:n], totals[:, 1:n])
        end
    end
    PP._destroy_persistent_foreach_scope!(PP._active_policy_scope_id())
end

# The per-region width search halves the width while the region keeps within
# the stop ratio of its best time, then keeps the fastest width only if it beats
# the full allotment by the margin.
@testset "Per-region width search" begin
    T = SpaceAGORA.SimulationModel.RhsRegionTuner
    feed!(t, cost) = for _ in 1:RHSDA_SE._REGION_SAMPLES
        RHSDA_SE._region_tuner_observe!(t, Int64(cost(t.width)))
    end
    # Dispatch dominated: every halving is faster, so the search runs to serial.
    t = T(16)
    while t.searching
        feed!(t, w -> 1000 + 100 * w)
    end
    @test t.width == 1
    # Work dominated: halving doubles the time, so it stops after one probe.
    t = T(16)
    while t.searching
        feed!(t, w -> 160_000 ÷ w)
    end
    @test t.width == 16
    # Interior optimum of work/w + d*w at w = 4.
    t = T(32)
    while t.searching
        feed!(t, w -> 16_000 ÷ w + 1000 * w)
    end
    @test t.width == 4
    # A narrower width within the margin does not displace the allotment.
    t = T(8)
    while t.searching
        feed!(t, w -> w == 8 ? 1000 : 980)
    end
    @test t.width == 8
    # The search re-runs after the reprobe interval.
    for _ in 1:RHSDA_SE._REGION_REPROBE
        RHSDA_SE._region_tuner_observe!(t, Int64(1))
    end
    @test t.searching && t.width == 8
end

@testset "Per-region width search labels its observations" begin
    T = SpaceAGORA.SimulationModel.RhsRegionTuner
    fake(tuning) = (; shared_buffers=(; rhs_region_tuning=Ref(tuning), rhs_region_tuners=Dict{Symbol, T}()))
    p = fake(true)
    # The first samples run at the full allotment; once the search narrows the
    # region, its calls must not be recorded as full-width observations.
    for _ in 1:RHSDA_SE._REGION_SAMPLES
        RHSDA_SE._rhs_region(w -> nothing, p, :probe, 8)
        @test RHSDA_SE._rhs_region_ran_full(p, :probe)
    end
    RHSDA_SE._rhs_region(w -> nothing, p, :probe, 8)
    @test p.shared_buffers.rhs_region_tuners[:probe].last_width < 8
    @test !RHSDA_SE._rhs_region_ran_full(p, :probe)
    # Search off, or a region never run: every observation is at full width.
    @test RHSDA_SE._rhs_region_ran_full(fake(false), :probe)
    @test RHSDA_SE._rhs_region_ran_full(fake(true), :never_run)
    # Unset: the tuner is off, under the adaptive policy too; auto restores the former default.
    withenv_plan("SPACEAGORA_RHS_REGION_WIDTH" => nothing) do
        @test !RHSDA_SE._rhs_region_width_enabled()
    end
    withenv_plan("SPACEAGORA_RHS_REGION_WIDTH" => "auto") do
        @test RHSDA_SE._rhs_region_width_enabled()
    end
    withenv_plan("SPACEAGORA_RHS_REGION_WIDTH" => "auto"; adaptive = false) do
        @test !RHSDA_SE._rhs_region_width_enabled()
    end
    withenv_plan("SPACEAGORA_RHS_REGION_WIDTH" => "on"; adaptive = false) do
        @test RHSDA_SE._rhs_region_width_enabled()
    end
    # An unrecognised setting is an error, not a silent "auto".
    withenv_plan("SPACEAGORA_RHS_REGION_WIDTH" => "8") do
        @test_throws ArgumentError RHSDA_SE._rhs_region_width_enabled()
    end
end

# With the search on, the width of every region changes from call to call
# while it searches; the derivative must not.
@testset "Per-region width search leaves the RHS bit-identical" begin
    planet = Earth()
    gravity_file = joinpath(normpath(joinpath(@__DIR__, "..", "..", "..")),
        "data", "planets", "gravity", "EarthGGM05C.csv")
    model = GravitationalHarmonicsModel(20, 20, gravity_file, planet)
    n = 37
    args = _rhs_direct_assembly_config(n_sats=n, effectors=(model, InverseSquaredGravityModel()))
    u = RHSDA_SE.build_initial_conditions(args)
    plan = (
        mode=:flat_constellation_effector_queue, allotment=max(2, Threads.nthreads()),
        scheduler=:static, dominant_axis=:flat_effector, policy_applied=false,
        effector_decision=(use_threads=false, allotment=1, mode=:off, policy_applied=false),
    )
    for effectors in ((model,), (model, InverseSquaredGravityModel()))
        a = _rhs_direct_assembly_config(n_sats=n, effectors=effectors)
        fresh_p() = begin
            p = ODEParams(n_sats=n, args=a)
            p.is_active .= true
            p.shared_buffers.rhs_env_config[] = withenv_plan(
                "SPACEAGORA_RHS_REDUCTION_MIN_SATS_PER_WORKER" => "1",
            ) do
                RHSDA_SE._snapshot_rhs_plan_env_config()
            end
            p
        end
        p_ref = fresh_p()
        ref = zero(u)
        withenv_plan("SPACEAGORA_RHS_REDUCTION_MIN_SATS_PER_WORKER" => "1") do
            RHSDA_SE._spacecraft_dynamics_flat_constellation_effector_queue!(ref, u, p_ref, 30.0, plan; rhs_kind=:full)
        end
        p = fresh_p()
        p.shared_buffers.rhs_region_tuning[] = true
        widths = Set{Int}()
        for _ in 1:60
            du = fill!(zero(u), 99.0)
            withenv_plan("SPACEAGORA_RHS_REDUCTION_MIN_SATS_PER_WORKER" => "1") do
                RHSDA_SE._spacecraft_dynamics_flat_constellation_effector_queue!(du, u, p, 30.0, plan; rhs_kind=:full)
            end
            @test isequal(ComponentArrays.getdata(du), ComponentArrays.getdata(ref))
            for t in values(p.shared_buffers.rhs_region_tuners)
                push!(widths, t.width)
            end
        end
        @test !isempty(p.shared_buffers.rhs_region_tuners)
        Threads.nthreads() > 1 && @test length(widths) > 1
    end
end

# The threaded reduction never paid in a measured case, so it stays off unless
# the env var asks for it.
@testset "RHS reduction is serial by default" begin
    withenv_plan("SPACEAGORA_RHS_REDUCTION_MIN_SATS_PER_WORKER" => nothing) do
        @test 4096 < RHSDA_SE._rhs_reduction_min_sats_per_worker() * 2
    end
    withenv_plan("SPACEAGORA_RHS_REDUCTION_MIN_SATS_PER_WORKER" => "64") do
        @test RHSDA_SE._rhs_reduction_min_sats_per_worker() == 64
    end

    # The floor only governs the reduction that is its own region. A harmonics-only
    # stack reduces inside its fused slice, so it never opens that region and the
    # floor cannot move it (4096 spacecraft, degree 50 vacuum, 16 threads measured
    # 1.08 with the serial default, which no code path explains).
    n = 37
    planet = Earth()
    gravity_file = joinpath(normpath(joinpath(@__DIR__, "..", "..", "..")),
        "data", "planets", "gravity", "EarthGGM05C.csv")
    plan = (
        mode=:flat_constellation_effector_queue, allotment=max(2, Threads.nthreads()),
        scheduler=:static, dominant_axis=:flat_effector, policy_applied=false,
        effector_decision=(use_threads=false, allotment=1, mode=:off, policy_applied=false),
    )
    function opened_regions(effectors, floor)
        args = _rhs_direct_assembly_config(n_sats=n, effectors=effectors)
        u = RHSDA_SE.build_initial_conditions(args)
        p = ODEParams(n_sats=n, args=args)
        p.is_active .= true
        p.shared_buffers.rhs_region_tuning[] = true
        withenv_plan("SPACEAGORA_RHS_REDUCTION_MIN_SATS_PER_WORKER" => floor) do
            RHSDA_SE._spacecraft_dynamics_flat_constellation_effector_queue!(
                fill!(zero(u), 99.0), u, p, 30.0, plan; rhs_kind=:full)
        end
        return keys(p.shared_buffers.rhs_region_tuners)
    end
    harmonics = (GravitationalHarmonicsModel(6, 6, gravity_file, planet),)
    for floor in (nothing, "1")
        @test :rhs_flat_reduce ∉ opened_regions(harmonics, floor)
    end
    # A queue-only effector (gravity gradient) keeps the reduction a region of its own.
    unfused = (InverseSquaredGravityModel(), InverseSquaredGravityModel(gravity_gradient=true))
    @test :rhs_flat_reduce ∉ opened_regions(unfused, nothing)
    Threads.nthreads() > 1 && @test :rhs_flat_reduce ∈ opened_regions(unfused, "1")
    # Batchable effectors alone reduce inside the assembly region, floor or not.
    batchable_only = (InverseSquaredGravityModel(),)
    for floor in (nothing, "1")
        @test :rhs_flat_reduce ∉ opened_regions(batchable_only, floor)
    end
    SpaceAGORA.SimulationModel.ParallelPolicy._destroy_persistent_foreach_scope!(
        SpaceAGORA.SimulationModel.ParallelPolicy._active_policy_scope_id())
end

# SPACEAGORA_HARMONICS_BATCH_SPIN_BARRIER: 1/0 force the barrier, `auto` (the
# default) probes both arms during the solve and keeps the faster.
@testset "Spin barrier env modes" begin
    PP = SpaceAGORA.SimulationModel.ParallelPolicy
    for (raw, mode) in ((nothing, :auto), ("auto", :auto), (" AUTO ", :auto), ("1", :on), ("on", :on),
                        ("true", :on), ("0", :off), ("off", :off), ("false", :off))
        withenv_plan("SPACEAGORA_HARMONICS_BATCH_SPIN_BARRIER" => raw) do
            @test PP.harmonics_batch_spin_barrier_mode() === mode
            # Only a forced `on` counts as enabled for the pre-solve paths.
            @test PP.harmonics_batch_spin_barrier_enabled() == (mode === :on)
            @test RHSDA_SE._snapshot_rhs_plan_env_config().harmonics_batch_spin_barrier === mode
        end
    end
    withenv_plan("SPACEAGORA_HARMONICS_BATCH_SPIN_BARRIER" => "sometimes") do
        @test_throws ArgumentError PP.harmonics_batch_spin_barrier_mode()
    end
    # Resolution per call: forced modes ignore the tuner; auto follows its arm,
    # and is off where there is no tuner.
    T = SpaceAGORA.SimulationModel.SpinBarrierTuner
    env_for(raw) = withenv_plan(() -> RHSDA_SE._snapshot_rhs_plan_env_config(),
        "SPACEAGORA_HARMONICS_BATCH_SPIN_BARRIER" => raw)
    for on in (false, true)
        t = T(); t.on = on
        p = (; shared_buffers=(; spin_barrier_tuner=t))
        @test RHSDA_SE._spin_barrier_active(p, env_for("1"))
        @test !RHSDA_SE._spin_barrier_active(p, env_for("0"))
        @test RHSDA_SE._spin_barrier_active(p, env_for("auto")) == on
    end
    @test !RHSDA_SE._spin_barrier_active(nothing, env_for("auto"))
    # The barrier lifts the flat route's floor; without it the floor applies.
    env = env_for("auto")
    @test RHSDA_SE._rhs_flat_default_admits(env, 64, 32, true)
    @test !RHSDA_SE._rhs_flat_default_admits(env, 64, 32, false)
end

@testset "Spin barrier auto: decision logic" begin
    T = SpaceAGORA.SimulationModel.SpinBarrierTuner
    SE = RHSDA_SE
    span = SE._SPIN_WINDOWS * SE._SPIN_SAMPLES
    fake() = (; shared_buffers=(; rhs_plan_step_cache=Ref{Any}(:cached), solve_width=Ref{Any}(nothing)))
    observe!(p, t, ns) = SE._spin_barrier_observe!(p, t, Int64(ns))
    # Run calls costing cost(t) until the current probe decides; returns the call count.
    probe!(p, t, cost) = (n = 0; while t.probing; observe!(p, t, cost(t)); n += 1; end; n)
    arm(on_ns, off_ns) = t -> t.on ? on_ns : off_ns
    first_solve() = (t = T(); SE._spin_barrier_tuner_reset!(t, true); t)
    # Past the quick look, whose arms were too close to settle on.
    fresh() = (t = first_solve(); t.phase = 1; t.skip = SE._SPIN_SETTLE; t)

    # The pinning tests leave the flag set when they run first in this process.
    pinned = SpaceAGORA.ParallelProfiles._THREADS_PINNED
    pinned[] = false
    # The quick look leaves a far slower arm after a few calls.
    quick = SE._SPIN_QUICK_SETTLE + SE._SPIN_QUICK_SAMPLES
    p = fake(); t = first_solve()
    n_off = 0
    probe!(p, t, t -> (n_off += !t.on; t.on ? 500 : 1000))
    @test n_off == quick && t.incumbent && t.on && t.period == SE._SPIN_REPROBE
    p = fake(); t = first_solve()
    @test probe!(p, t, arm(9000, 1000)) == quick + SE._SPIN_SETTLE + SE._SPIN_SAMPLES
    @test !t.incumbent && !t.on
    # One that is a little slower on every call is left early: sooner on pinned threads,
    # whose spinners cannot share a core at first.
    for (pin, windows) in ((false, SE._SPIN_QUICK_WINDOWS), (true, SE._SPIN_QUICK_WINDOWS_PINNED))
        pinned[] = pin
        p = fake(); t = first_solve()
        @test probe!(p, t, arm(1250, 1000)) == quick + SE._SPIN_SETTLE + windows * SE._SPIN_SAMPLES
        @test !t.incumbent && !t.on
    end
    pinned[] = false
    # A pool that starts slow, too slow for its first span to win, still wins on the second.
    p = fake(); t = first_solve()
    n_off = 0; k = Ref(0)
    n = probe!(p, t, t -> (n_off += !t.on; t.on ? (k[] += 1; k[] < 140 ? 1400 : 500) : 1000))
    @test n_off == quick && t.incumbent && n == quick + SE._SPIN_SETTLE + 2 * span
    # Long calls that span a callback do not make the barrier lose, nor win.
    for (on_ns, wins) in ((900, true), (980, false))
        p = fake(); t = first_solve()
        k = Ref(0)
        n = probe!(p, t, t -> (k[] += 1; (t.on ? on_ns : 1000) + (k[] % 16 == 0 ? 3000 : 0)))
        @test n > 2 * span          # the full comparison decided
        @test t.incumbent == wins
    end
    # Rare long stalls that make a mostly fast barrier slower overall.
    p = fake(); t = first_solve()
    k = Ref(0)
    probe!(p, t, t -> t.on ? (k[] += 1; k[] % 64 == 0 ? 60_000 : 500) : 1000)
    @test !t.incumbent

    # Starts off and times the incumbent over the full span before switching.
    p = fake(); t = fresh()
    @test !t.on && !t.incumbent && t.probing
    for _ in 1:(SE._SPIN_SETTLE + span - 1)
        observe!(p, t, 1000)
    end
    @test !t.on
    observe!(p, t, 1000)
    @test t.on && t.probing                                    # now timing the challenger
    @test p.shared_buffers.rhs_plan_step_cache[] === nothing   # cached plan dropped
    # A challenger ahead by more than the margin takes over after its full span.
    n = probe!(p, t, arm(500, 1000))
    @test n == SE._SPIN_SETTLE + span
    @test t.on && t.incumbent
    @test t.switches == 1 && t.probes == 1 && t.period == SE._SPIN_REPROBE

    # It reprobes after the period; if the barrier now loses, the solve goes back.
    for _ in 1:t.period
        observe!(p, t, 500)
    end
    @test t.probing
    probe!(p, t, arm(2000, 1000))
    @test !t.on && !t.incumbent && t.switches == 2 && t.period == SE._SPIN_REPROBE

    # A clearly slower challenger is cut after one window, and the period
    # doubles while the choice holds.
    p = fake(); t = fresh()
    n = probe!(p, t, arm(9000, 1000))
    @test n == 2 * SE._SPIN_SETTLE + span + SE._SPIN_SAMPLES
    @test !t.on && !t.incumbent && t.switches == 0
    @test t.period == 2 * SE._SPIN_REPROBE
    @test p.shared_buffers.rhs_plan_step_cache[] === nothing
    for k in 2:10
        for _ in 1:t.period
            observe!(p, t, 1000)
        end
        probe!(p, t, arm(9000, 1000))
    end
    @test t.period == SE._SPIN_REPROBE_MAX && !t.on

    # Faster by less than the margin: the incumbent stays.
    p = fake(); t = fresh()
    probe!(p, t, arm(980, 1000))
    @test !t.incumbent && !t.on

    # Means, not medians: a challenger fast on most calls but with rare long
    # stalls that make it slower overall does not take over.
    p = fake(); t = fresh()
    k = Ref(0)
    probe!(p, t, t -> t.on ? (k[] += 1; k[] % 64 == 0 ? 60_000 : 500) : 1000)
    @test !t.incumbent

    # Settle calls after a switch are not samples: a slow start on the new arm
    # (pool start-up) does not decide the probe.
    p = fake(); t = fresh()
    probe!(p, t, t -> t.skip > 0 ? 10^9 : (t.on ? 500 : 1000))
    @test t.incumbent
end

@testset "Spin barrier auto: observations labelled by arm" begin
    T = SpaceAGORA.SimulationModel.SpinBarrierTuner
    R = SpaceAGORA.SimulationModel.RhsRegionTuner
    t = T(); RHSDA_SE._spin_barrier_tuner_reset!(t, true)
    p = (; shared_buffers=(; spin_barrier_tuner=t, rhs_region_tuning=Ref(false),
        rhs_region_tuners=Dict{Symbol, R}(), rhs_plan_step_cache=Ref{Any}(nothing)))
    @test RHSDA_SE._rhs_region_ran_full(p, :rhs_harmonics_batch)        # incumbent arm
    t.on = true                                                           # challenger arm
    @test !RHSDA_SE._rhs_region_ran_full(p, :rhs_harmonics_batch)
    @test !RHSDA_SE._rhs_region_ran_full(p, :rhs_flat_queue)
    t.incumbent = true                                                    # settled on
    @test RHSDA_SE._rhs_region_ran_full(p, :rhs_harmonics_batch_spin)
    t.enabled = false; t.incumbent = false                                # forced modes: no probe
    @test RHSDA_SE._rhs_region_ran_full(p, :rhs_harmonics_batch_spin)
end

# The arm (dispatch, and with it the default route's floors) changes from call
# to call under auto; the derivative and the solve must not.
@testset "Spin barrier on/off/auto leave the RHS and the solve bit-identical" begin
    PP = SpaceAGORA.SimulationModel.ParallelPolicy
    planet = Earth()
    gravity_file = joinpath(normpath(joinpath(@__DIR__, "..", "..", "..")),
        "data", "planets", "gravity", "EarthGGM05C.csv")
    model = GravitationalHarmonicsModel(20, 20, gravity_file, planet)
    n = 37
    args = _rhs_direct_assembly_config(n_sats=n, effectors=(model,))
    u = RHSDA_SE.build_initial_conditions(args)
    fresh_p(raw) = begin
        p = ODEParams(n_sats=n, args=args)
        p.is_active .= true
        p.shared_buffers.rhs_env_config[] = withenv_plan(() -> RHSDA_SE._snapshot_rhs_plan_env_config(),
            "SPACEAGORA_HARMONICS_BATCH_SPIN_BARRIER" => raw)
        p
    end
    rhs(p) = (du = fill!(zero(u), 99.0); RHSDA_SE.spacecraft_dynamics!(du, u, p, 30.0); ComponentArrays.getdata(du))
    ref = rhs(fresh_p("0"))
    @test !any(==(99.0), ref)
    @test isequal(rhs(fresh_p("1")), ref)
    p = fresh_p("auto")
    RHSDA_SE._spin_barrier_tuner_reset!(p.shared_buffers.spin_barrier_tuner, true)
    arms = Set{Bool}()
    calls = RHSDA_SE._SPIN_SETTLE + RHSDA_SE._SPIN_WINDOWS * RHSDA_SE._SPIN_SAMPLES + 40
    same = true
    for k in 1:calls
        push!(arms, p.shared_buffers.spin_barrier_tuner.on)
        same &= isequal(rhs(p), ref)
    end
    @test same
    @test arms == Set([false, true])
    PP._destroy_persistent_foreach_scope!(PP._active_policy_scope_id())

    finals = Dict{String, Vector{Float64}}()
    for raw in ("0", "1", "auto")
        sol = withenv_plan("SPACEAGORA_HARMONICS_BATCH_SPIN_BARRIER" => raw) do
            SpaceAGORA.run_simulation(_rhs_direct_assembly_config(n_sats=n, effectors=(model,));
                return_solution=true)
        end
        s = sol isa Tuple ? last(sol) : sol
        finals[raw] = copy(ComponentArrays.getdata(s.u[end]))
    end
    @test isequal(finals["1"], finals["0"])
    @test isequal(finals["auto"], finals["0"])
end

# The solve's callback regions (thermal, density, control) stay on the channel
# pool whatever the spin arm is: the spin workers pick a request up ms late.
@testset "Callback regions stay on the channel pool" begin
    CB = SpaceAGORA.SimulationModel.SimulationCallbacks
    PP = SpaceAGORA.SimulationModel.ParallelPolicy
    args = _rhs_direct_assembly_config(n_sats=3)
    for spin in (true, false)
        p = ODEParams(n_sats=3, args=args)
        p.shared_buffers.rhs_env_config[] = withenv_plan(() -> RHSDA_SE._snapshot_rhs_plan_env_config(),
            "SPACEAGORA_HARMONICS_BATCH_SPIN_BARRIER" => (spin ? "1" : "0"))
        PP._destroy_persistent_foreach_scope!(PP._active_policy_scope_id())
        seen = zeros(Int, 3)
        CB._callback_foreach(p, :thermal_callback, 3, 3) do i
            seen[i] += 1
        end
        @test seen == [1, 1, 1]
        opened = any(key -> key[2] === :thermal_callback, keys(PP._persistent_foreach_pools))
        Threads.nthreads() > 1 && @test opened
    end
    PP._destroy_persistent_foreach_scope!(PP._active_policy_scope_id())
end

# A solve is about a thousand RHS calls, so one that restarts the probe on the
# off arm spends most of them there. The next solve of the same workload starts
# on the arm the last auto solve ended on; the probe still runs and can correct it.
@testset "A solve starts on the spin-barrier arm the last one ended on" begin
    T = SpaceAGORA.SimulationModel.SpinBarrierTuner
    stub() = (; shared_buffers=(; spin_barrier_tuner=T(), rhs_plan_step_cache=Ref{Any}(nothing)))
    key = (8, 4)
    saved = RHSDA_SE._SPIN_BARRIER_CARRY[]
    try
        RHSDA_SE._SPIN_BARRIER_CARRY[] = nothing
        first_p = stub()
        t1 = first_p.shared_buffers.spin_barrier_tuner
        RHSDA_SE._spin_barrier_start_solve!(first_p, t1, true, key)
        @test !t1.on && !t1.incumbent && t1.probing
        t1.incumbent = true                                  # the probe settled on the barrier
        RHSDA_SE._spin_barrier_finish_solve!(t1, key)

        second_p = stub()
        t2 = second_p.shared_buffers.spin_barrier_tuner
        RHSDA_SE._spin_barrier_start_solve!(second_p, t2, true, key)
        @test t2.on && t2.incumbent
        @test t2.probing && t2.phase == 1 && t2.skip == RHSDA_SE._SPIN_SETTLE

        # A solve that is not under `auto` neither starts on the inherited arm nor records its own.
        third_p = stub()
        t3 = third_p.shared_buffers.spin_barrier_tuner
        RHSDA_SE._spin_barrier_start_solve!(third_p, t3, false, key)
        @test !t3.on && !t3.incumbent
        t3.incumbent = false
        RHSDA_SE._spin_barrier_finish_solve!(t3, key)
        @test RHSDA_SE._SPIN_BARRIER_CARRY[].arm
    finally
        RHSDA_SE._SPIN_BARRIER_CARRY[] = saved
    end
end

# The reprobe schedule counts RHS calls of the process. After the first solve
# settles on the barrier, later solves must not run the 10x slower off arm
# for a probe of their own each. A different workload key carries nothing.
@testset "The spin-barrier reprobe schedule carries across solves of one workload" begin
    SE = RHSDA_SE
    T = SpaceAGORA.SimulationModel.SpinBarrierTuner
    saved = SE._SPIN_BARRIER_CARRY[]
    p = (; shared_buffers=(; rhs_plan_step_cache=Ref{Any}(nothing), solve_width=Ref{Any}(nothing)))
    t = T()
    # One solve of 1000 calls, the off arm 10x slower; returns the off-arm calls.
    function solve!(key)
        SE._spin_barrier_start_solve!(p, t, true, key)
        n_off = 0
        for _ in 1:1000
            n_off += !t.on
            SE._spin_barrier_observe!(p, t, t.on ? Int64(1_000) : Int64(10_000))
        end
        SE._spin_barrier_finish_solve!(t, key)
        return n_off
    end
    try
        SE._SPIN_BARRIER_CARRY[] = nothing
        off_calls = [solve!((4096, 64)) for _ in 1:3]
        @test t.incumbent
        @test off_calls[1] > 0           # the first solve starts off and probes
        # Two more solves span ~2000 calls: at most the one reprobe the
        # schedule owes (a cut challenger), not one probe per solve.
        @test sum(off_calls[2:end]) <= SE._SPIN_SETTLE + SE._SPIN_SAMPLES

        # Another spacecraft count, or another inner budget, starts over.
        @test solve!((64, 64)) == off_calls[1]
        @test solve!((64, 64)) <= SE._SPIN_SETTLE + SE._SPIN_SAMPLES
        @test solve!((64, 12)) == off_calls[1]
    finally
        SE._SPIN_BARRIER_CARRY[] = saved
    end
end

# Every sample the engine builds carries the run index of the spacecraft it
# describes (`StateSample.spacecraft_index`). The probes record what each route
# hands them: a sample for spacecraft k must carry k and spacecraft k's position.
using StaticArrays: SVector, SMatrix
using RecursiveArrayTools: ArrayPartition

struct _RHSDAIndexProbe <: SpaceAGORA.AbstractForceTorqueModel
    seen::Vector{Tuple{Int, SVector{3, Float64}}}
    lock::ReentrantLock
end
_RHSDAIndexProbe() = _RHSDAIndexProbe(Tuple{Int, SVector{3, Float64}}[], ReentrantLock())
_rhsda_record!(m, x) = lock(() -> push!(m.seen, (x.spacecraft_index, x.pos_ii)), m.lock)
const _RHSDA_Z3 = SVector(0.0, 0.0, 0.0)

function SpaceAGORA.wrench(m::_RHSDAIndexProbe, x::StateSample, env::EnvironmentSample, t::Float64)
    _rhsda_record!(m, x)
    return _RHSDA_Z3, _RHSDA_Z3
end
SpaceAGORA.gravity_backbone_kick_structure(::_RHSDAIndexProbe) = :velocity_kick_explicit
function SpaceAGORA.gravity_backbone_kick_acceleration_ii(m::_RHSDAIndexProbe, x::StateSample, env::EnvironmentSample, t::Float64)
    _rhsda_record!(m, x)
    return _RHSDA_Z3
end

# Position-only gravity: the gravity-backbone core and the articulated and
# attachment gravity callables sample it at each body.
struct _RHSDAGravityProbe <: SpaceAGORA.AbstractForceTorqueModel
    seen::Vector{Tuple{Int, SVector{3, Float64}}}
    lock::ReentrantLock
end
_RHSDAGravityProbe() = _RHSDAGravityProbe(Tuple{Int, SVector{3, Float64}}[], ReentrantLock())
SpaceAGORA.gravity_backbone_structure(::_RHSDAGravityProbe) = :position_only_static_gravity
function SpaceAGORA.gravity_backbone_acceleration_ii(m::_RHSDAGravityProbe, x::StateSample, env::EnvironmentSample, t::Float64)
    _rhsda_record!(m, x)
    return _RHSDA_Z3
end
SpaceAGORA.wrench(::_RHSDAGravityProbe, x::StateSample, env::EnvironmentSample, t::Float64) = (_RHSDA_Z3, _RHSDA_Z3)

function _rhsda_check_indices(seen, positions)
    @test !isempty(seen)
    @test all(((k, pos),) -> 1 <= k <= length(positions) && pos == positions[k], seen)
    @test sort!(unique(first.(seen))) == collect(eachindex(positions))
end

function _rhsda_index_params(args, n, mode)
    p = ODEParams(n_sats=n, args=args)
    p.is_active .= true
    p.shared_buffers.rhs_env_config[] = withenv_plan(RHSDA_SE._snapshot_rhs_plan_env_config,
        "SPACEAGORA_RHS_EXECUTION_MODE" => mode)
    return p
end

@testset "StateSample carries the spacecraft's run index" begin
    pos, vel = SVector(7.0e6, 0.0, 0.0), SVector(0.0, 7.5e3, 0.0)
    @test StateSample(pos, vel, 500.0).spacecraft_index == 0
    @test StateSample(pos, vel, 500.0; spacecraft_index=3).spacecraft_index == 3
    @test StateSample(pos, vel, 500.0, nothing, nothing, nothing).spacecraft_index == 0
    @test StateSample(pos, vel, 500.0, nothing, nothing, nothing, 2).spacecraft_index == 2
    # The parameterized six-field form of the default constructor before the
    # field existed: it still converts each argument to its field type.
    six = StateSample{Nothing}(pos, vel, 500, nothing, nothing, nothing)
    @test six.spacecraft_index == 0 && six.mass_kg === 500.0 && six.spacecraft === nothing
    @test StateSample{Nothing}(pos, vel, 500.0, nothing, nothing, nothing, 4).spacecraft_index == 4
    constructors = vcat(collect(methods(StateSample)), collect(methods(StateSample{Nothing})))
    @test !any(Base.isambiguous(a, b) for a in constructors, b in constructors if a !== b)

    n = 3
    probe = _RHSDAIndexProbe()
    args = _rhs_direct_assembly_config(n_sats=n, effectors=(InverseSquaredGravityModel(), probe))
    u = RHSDA_SE.build_initial_conditions(args)
    positions = [SVector{3, Float64}(u.sc[k].pos) for k in 1:n]

    @testset "engine sample builder" begin
        for k in 1:n
            x = RHSDA_SE.build_state_sample(u.sc[k], args.dynamics_model.spacecraft[k], false, k)
            @test x.spacecraft_index == k && x.pos_ii == positions[k]
        end
        @test RHSDA_SE.build_state_sample(u.sc[1], nothing, false).spacecraft_index == 0
    end

    for mode in ("serial", "satellite")
        @testset "full right-hand side, $mode execution" begin
            empty!(probe.seen)
            RHSDA_SE.spacecraft_dynamics!(zero(u), u, _rhsda_index_params(args, n, mode), 0.0)
            _rhsda_check_indices(probe.seen, positions)
        end
    end

    @testset "flat constellation queue" begin
        plan = (
            mode=:flat_constellation_effector_queue, allotment=1, scheduler=:static,
            dominant_axis=:effector, policy_applied=false,
            effector_decision=(use_threads=false, allotment=1, mode=:off, policy_applied=false),
        )
        empty!(probe.seen)
        RHSDA_SE._spacecraft_dynamics_flat_constellation_effector_queue!(
            zero(u), u, _rhsda_index_params(args, n, "auto"), 0.0, plan; rhs_kind=:full, partition=nothing)
        _rhsda_check_indices(probe.seen, positions)
    end

    for (label, rhs!) in (("split IMEX explicit remainder", RHSDA_SE.spacecraft_dynamics_explicit_remainder!),
                          ("multirate slow part", RHSDA_SE.spacecraft_dynamics_slow!))
        @testset "$label" begin
            empty!(probe.seen)
            rhs!(zero(u), u, _rhsda_index_params(args, n, "auto"), 0.0)
            _rhsda_check_indices(probe.seen, positions)
        end
    end

    @testset "gravity backbone core and kick samples" begin
        gravity, kick = _RHSDAGravityProbe(), _RHSDAIndexProbe()
        bargs = _rhs_direct_assembly_config(n_sats=n, effectors=(InverseSquaredGravityModel(), gravity, kick))
        bu = RHSDA_SE.build_initial_conditions(bargs)
        bp = _rhsda_index_params(bargs, n, "auto")
        q, dq = RHSDA_SE._gravity_backbone_initial_states(bu, bargs)
        RHSDA_SE.spacecraft_dynamics_gravity_backbone!(zero(dq), dq, q, bp, 0.0)
        _rhsda_check_indices(gravity.seen, positions)
        state = ArrayPartition(deepcopy(dq), deepcopy(q))
        RHSDA_SE._gravity_backbone_half_kick!(state, bp, 0.0, 1.0)
        _rhsda_check_indices(kick.seen, positions)
    end

    @testset "articulated and attachment gravity callables" begin
        gravity = _RHSDAGravityProbe()
        gargs = _rhs_direct_assembly_config(n_sats=n, effectors=(gravity,))
        gp = _rhsda_index_params(gargs, n, "auto")
        r = SVector(7.0e6, 1.0e5, -2.0e5)
        for k in 1:n
            empty!(gravity.seen)
            RHSDA_SE._gravity_only_acceleration_ii(gp, r, 0.0; sat_idx=k)
            @test first.(gravity.seen) == [k]
            g = RHSDA_SE._ArticulatedGravity(gp, 0.0, SMatrix{3, 3, Float64, 9}(1, 0, 0, 0, 1, 0, 0, 0, 1),
                gargs.dynamics_model.spacecraft[k], gargs.dynamics_model.dynamic_effectors, k)
            empty!(gravity.seen)
            SpaceAGORA.SimulationModel.CompliantAttachmentDynamics.relative_gravity(g, r, SVector(1.0, 0.0, 0.0), _RHSDA_Z3)
            @test first.(gravity.seen) == [k, k]
        end
    end

    @testset "operational segment context" begin
        context = SpaceAGORA.MissionWorkflow._segment_context(u, 0.0, args, nothing)
        @test [x.spacecraft_index for x in context.spacecraft] == collect(1:n)
    end
end

@testset "the flat route's buffered state sample is the one built from the state" begin
    # The flat route evaluates wrench effectors with a sample it rebuilds from
    # its per-satellite buffers, where every other route builds it from the
    # state. Field for field the two must be the same, with and without
    # attitude, including fields no current effector reads.
    plan = (
        mode=:flat_constellation_effector_queue, allotment=1, scheduler=:static,
        dominant_axis=:effector, policy_applied=false,
        effector_decision=(use_threads=false, allotment=1, mode=:off, policy_applied=false),
    )
    n = 3
    for orientation_sim in (false, true)
        args = _rhs_direct_assembly_config(n_sats=n, effectors=(InverseSquaredJ2GravityModel(), _RHSDAIndexProbe()),
                                           orientation_sim=orientation_sim)
        u = RHSDA_SE.build_initial_conditions(args)
        p = _rhsda_index_params(args, n, "auto")
        RHSDA_SE._spacecraft_dynamics_flat_constellation_effector_queue!(
            zero(u), u, p, 0.0, plan; rhs_kind=:full, partition=nothing)
        @test length(p.shared_buffers.rhs_flat_state_pos_ii[]) >= n
        for k in 1:n
            flat = RHSDA_SE._rhs_flat_state_sample_from_buffers(
                p.shared_buffers, args.dynamics_model.spacecraft, k, orientation_sim)
            built = RHSDA_SE.build_state_sample(u.sc[k], args.dynamics_model.spacecraft[k], orientation_sim, k)
            @test typeof(flat) === typeof(built)
            for field in fieldnames(StateSample)
                @test getfield(flat, field) === getfield(built, field)
            end
            @test (built.q_ib === nothing) == !orientation_sim
        end
    end
end

# With the spin barrier on, every RHS region runs on the spin pool: the channel
# pool opens none (its pools are created on first use, keyed by region source),
# and the derivative matches the channel route bit for bit. With it off, the
# regions keep their own channel pools.
const RHSDA_PP = SpaceAGORA.SimulationModel.ParallelPolicy

_rhsda_channel_sources() = Set(
    key[2] for key in keys(RHSDA_PP._persistent_foreach_worker_pools) if startswith(String(key[2]), "rhs_"))

function _rhsda_spin_env(spin::Bool)
    return withenv_plan("SPACEAGORA_HARMONICS_BATCH_SPIN_BARRIER" => (spin ? "1" : "0")) do
        RHSDA_SE._snapshot_rhs_plan_env_config()
    end
end

# Returns the derivative and the RHS regions the channel pool opened.
function _rhsda_run_rhs(effectors::Tuple, planet, spin::Bool, fused::Bool)
    n, t = 37, 30.0
    plan = (
        mode=:flat_constellation_effector_queue, allotment=max(2, Threads.nthreads()),
        scheduler=:static, dominant_axis=:flat_effector, policy_applied=false,
        effector_decision=(use_threads=false, allotment=1, mode=:off, policy_applied=false),
    )
    args = _rhs_direct_assembly_config(n_sats=n, effectors=effectors, planet=planet,
        density_model=ExponentialAtmosphereModel(planet))
    u = RHSDA_SE.build_initial_conditions(args)
    p = ODEParams(n_sats=n, args=args)
    RHSDA_SE._initialize_save_cache_buffers!(p)
    p.is_active .= true
    p.shared_buffers.rhs_env_config[] = _rhsda_spin_env(spin)
    RHSDA_PP._destroy_persistent_foreach_scope!(RHSDA_PP._active_policy_scope_id())
    du = fill!(zero(u), 99.0)
    if fused
        RHSDA_SE._spacecraft_dynamics_flat_constellation_effector_queue!(du, u, p, t, plan; rhs_kind=:full)
    else
        # The unfused composition opens the atmosphere, pre-pass and reduction regions.
        RHSDA_SE._prefill_shared_body_samples!(p, t, u.sc, effectors)
        RHSDA_SE._prefill_environment_samples!(p, t, u.sc; atmosphere=true)
        RHSDA_SE._accumulate_dynamic_effectors_flat_batch!(u.sc, p, t, effectors, plan)
        totals = p.shared_buffers.rhs_flat_effector_totals[]
        for i in 1:n
            RHSDA_SE._assemble_flat_satellite!(
                du.sc, u.sc, ComponentArrays.getdata(du), ComponentArrays.getdata(u),
                p, t, totals, args.dynamics_model.spacecraft,
                p.shared_buffers.debug_control[], 0, :full, i)
        end
    end
    return copy(ComponentArrays.getdata(du)), _rhsda_channel_sources()
end

@testset "Spin barrier covers every RHS region" begin
    repo = normpath(joinpath(@__DIR__, "..", "..", ".."))
    spice = joinpath(repo, "data/GRAMSuite.jl/GRAM Suite 2.0", "SPICE")
    planet = Earth("", spice)
    gravity_file = joinpath(repo, "data", "planets", "gravity", "EarthGGM05C.csv")
    stacks = (
        (AerodynamicCoefficientfM(),),
        (GravitationalHarmonicsModel(6, 6, gravity_file, planet),
            SolarRadiationPressureModel(1.2, 12.0; direct=true, albedo=true, ir=true)),
    )
    for effectors in stacks, fused in (true, false)
        off, off_opened = _rhsda_run_rhs(effectors, planet, false, fused)
        on, on_opened = _rhsda_run_rhs(effectors, planet, true, fused)
        @test isequal(on, off)
        @test isempty(on_opened)
        Threads.nthreads() > 1 && @test !isempty(off_opened)
    end

    # A region such as the final assembly takes the same route.
    args = _rhs_direct_assembly_config(n_sats=3)
    for spin in (true, false)
        p = ODEParams(n_sats=3, args=args)
        p.shared_buffers.rhs_env_config[] = _rhsda_spin_env(spin)
        RHSDA_PP._destroy_persistent_foreach_scope!(RHSDA_PP._active_policy_scope_id())
        seen = zeros(Int, 3)
        RHSDA_SE._rhs_foreach_worker(p, :rhs_assembly, 3, 3) do _, i
            seen[i] += 1
        end
        @test seen == [1, 1, 1]
        Threads.nthreads() > 1 && @test (:rhs_assembly in _rhsda_channel_sources()) == !spin
    end
    RHSDA_PP._destroy_persistent_foreach_scope!(RHSDA_PP._active_policy_scope_id())
end

# The batchable effectors (SRP, N-body, inverse-square) fill their slots inside
# a parallel region that is already open -- the first pre-pass, or the assembly
# region for a stack of nothing else -- not in a serial sweep before it, which
# capped the speedup at any thread count.
#
# The seam: a plan that records the batchable slots whenever the RHS reads its
# `allotment`. Every dispatch reads the allotment on the calling thread right
# before it opens a region, so a nonzero slot at the first read after the
# scratch is sized means a serial sweep wrote it ahead of the first region. (A correct result alone cannot tell the routes
# apart: both fill the same slots.)
struct BatchableSlotSpyPlan{P, F}
    plan::P
    probe::F
end
Base.propertynames(s::BatchableSlotSpyPlan) = propertynames(getfield(s, :plan))
function Base.getproperty(s::BatchableSlotSpyPlan, name::Symbol)
    name === :allotment && getfield(s, :probe)()
    return getproperty(getfield(s, :plan), name)
end

const RHSDA_BATCHABLE_PLAN = (
    mode=:flat_constellation_effector_queue, allotment=max(2, Threads.nthreads()),
    scheduler=:static, dominant_axis=:flat_effector, policy_applied=false,
    effector_decision=(use_threads=false, allotment=1, mode=:off, policy_applied=false),
)

function _rhsda_batchable_stacks()
    planet = Earth()
    gravity_file = joinpath(normpath(joinpath(@__DIR__, "..", "..", "..")),
        "data", "planets", "gravity", "EarthGGM05C.csv")
    harmonics = GravitationalHarmonicsModel(6, 6, gravity_file, planet)
    return planet, (
        ("harmonics + J2", (harmonics, InverseSquaredJ2GravityModel())),
        ("drag + harmonics + J2", (AerodynamicCoefficientfM(), harmonics, InverseSquaredJ2GravityModel())),
        ("drag + J2", (AerodynamicCoefficientfM(), InverseSquaredJ2GravityModel())),
        ("J2 + inverse square", (InverseSquaredJ2GravityModel(), InverseSquaredGravityModel())),
    )
end

function _rhsda_batchable_params(args, n, inactive)
    p = ODEParams(n_sats=n, args=args)
    RHSDA_SE._initialize_save_cache_buffers!(p)
    p.is_active .= true
    p.is_active[inactive] .= false
    return p
end

@testset "Batchable slots are written inside a pre-pass or assembly region, not by a serial sweep" begin
    planet, stacks = _rhsda_batchable_stacks()
    n = 37
    for (label, effectors) in stacks
        args = _rhs_direct_assembly_config(n_sats=n, effectors=effectors, planet=planet,
            density_model=ExponentialAtmosphereModel(planet))
        u = RHSDA_SE.build_initial_conditions(args)
        p = _rhsda_batchable_params(args, n, [1, 9, 37])
        batchable = findall(e -> e isa InverseSquaredJ2GravityModel || e isa InverseSquaredGravityModel, effectors)
        seen = Float64[]
        probe = () -> begin
            slots = p.shared_buffers.rhs_flat_effector_partials[]
            # Before the call sizes the scratch there is nothing to have written.
            size(slots, 3) >= n && push!(seen, sum(abs, view(slots, 1:3, batchable, 1:n)))
        end
        RHSDA_SE._spacecraft_dynamics_flat_constellation_effector_queue!(
            fill!(zero(u), 99.0), u, p, 30.0, BatchableSlotSpyPlan(RHSDA_BATCHABLE_PLAN, probe); rhs_kind=:full)
        # Later reads follow regions that legitimately wrote them (aero, then harmonics).
        @test !isempty(seen) && iszero(first(seen))
        # Control: the slots are filled by the end of the call.
        @test sum(abs, view(p.shared_buffers.rhs_flat_effector_partials[], 1:3, batchable, 1:n)) > 0
    end
    PP = SpaceAGORA.SimulationModel.ParallelPolicy
    PP._destroy_persistent_foreach_scope!(PP._active_policy_scope_id())
end

# The threaded flat route, a single-worker flat route and the serial route give
# the same derivative bit for bit, with spacecraft inactive at the ends and in
# the gaps between slices.
@testset "Batchable effectors give the serial route's bits on the threaded flat route" begin
    planet, stacks = _rhsda_batchable_stacks()
    n = 37
    serial_env = withenv_plan(RHSDA_SE._snapshot_rhs_plan_env_config, "SPACEAGORA_RHS_EXECUTION_MODE" => "serial")
    for (label, effectors) in stacks, inactive in (Int[], [1, 2, 9, 10, 11, 36, 37])
        args = _rhs_direct_assembly_config(n_sats=n, effectors=effectors, planet=planet,
            density_model=ExponentialAtmosphereModel(planet))
        u = RHSDA_SE.build_initial_conditions(args)
        p = _rhsda_batchable_params(args, n, inactive)
        p.shared_buffers.rhs_env_config[] = serial_env
        serial = fill!(zero(u), 99.0)
        RHSDA_SE.spacecraft_dynamics!(serial, u, p, 30.0)
        for allotment in (1, max(2, Threads.nthreads()))
            p = _rhsda_batchable_params(args, n, inactive)
            flat = fill!(zero(u), 99.0)
            RHSDA_SE._spacecraft_dynamics_flat_constellation_effector_queue!(
                flat, u, p, 30.0, merge(RHSDA_BATCHABLE_PLAN, (allotment=allotment,)); rhs_kind=:full)
            @test isequal(ComponentArrays.getdata(flat), ComponentArrays.getdata(serial))
        end
    end
    PP = SpaceAGORA.SimulationModel.ParallelPolicy
    PP._destroy_persistent_foreach_scope!(PP._active_policy_scope_id())
end
