module QuaternionPIDControlTests
# QuaternionPIDAttitudeControlModel with synthetic parameters: the error quaternion, the
# torque law, the integrators and wheel-momentum bookkeeping against hand evaluation, the
# momentum manager's rod law, the lifecycle hooks, and one closed-loop smoke run.
using Test, LinearAlgebra, StaticArrays, Serialization, SpaceAGORA

const SM = SpaceAGORA.SimulationModel
const C = SpaceAGORA.Conformance
const CH = SM.ControlHooks
const L = SpaceAGORA.SimulationLifecycle
const Z3 = SVector(0.0, 0.0, 0.0)
const J = SMatrix{3, 3, Float64, 9}(diagm([2.0, 3.0, 4.0]))

# A circular-orbit state: the LVLH triad is x_l = +y, y_l = -z, z_l = -x (position on +x, velocity +y).
const POS = SVector(7.0e6, 0.0, 0.0)
const VEL = SVector(0.0, 7.5e3, 0.0)
const R_LI = SMatrix{3, 3, Float64, 9}(0.0, 0.0, -1.0, 1.0, 0.0, 0.0, 0.0, -1.0, 0.0)   # rows: x_l, y_l, z_l
const W_LVLH = cross(POS, VEL) / dot(POS, POS)                                            # inertial, = (0, 0, w0)

# State tuple the engine hands update_control!; the attitude is the LVLH-aligned one rotated by `theta` about body x.
function state(; theta=0.0, w_extra=Z3)
    R = SMatrix{3, 3, Float64, 9}(1.0, 0.0, 0.0, 0.0, cos(theta), -sin(theta), 0.0, sin(theta), cos(theta))' * R_LI
    q = SM.dcm_to_quaternion(R)
    @assert SM.rot(q) ≈ R
    return (sc=[(pos=POS, vel=VEL, q=q, ω=R * W_LVLH + w_extra)],), R
end

model(; kwargs...) = CH.QuaternionPIDAttitudeControlModel(; inertia=J, kw=[-2.0, -3.0, -4.0], kq=[-1.0, -2.0, -3.0],
    ki=[-0.1, -0.2, -0.3], record_history=true, kwargs...)

@testset "QuaternionPIDAttitudeControlModel" begin
    @testset "error quaternion: all four branches give the shortest rotation" begin
        for axis in ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], normalize([1.0, 2.0, -1.0])), ang in (0.3, 2.0, 3.0, -2.5)
            a = SVector{3, Float64}(axis); K = [0 -a[3] a[2]; a[3] 0 -a[1]; -a[2] a[1] 0]
            R_e = SMatrix{3, 3, Float64, 9}(I + sin(ang) * K + (1 - cos(ang)) * K * K)
            # identity command: the error rotation is R_bi R_li', so R_bi = R_e R_li
            q_ib = SVector{4, Float64}(SM.dcm_to_quaternion(R_e * R_LI))
            q, = SM.QuaternionMath.lvlh_error_quaternion(POS, VEL, q_ib, SVector(0.0, 0.0, 0.0, 1.0))
            @test q[4] >= 0.0 && norm(q) ≈ 1.0
            @test SM.rot(q) ≈ R_e atol=1e-12
        end
        @test SM.QuaternionMath.lvlh_error_quaternion(Z3, VEL, SVector(0.0, 0.0, 0.0, 1.0), SVector(0.0, 0.0, 0.0, 1.0)) === nothing
    end

    @testset "aligned, zero relative rate: the held torque is w x J w; the wheel torque adds w x h" begin
        m = model(h_wheels_0=SVector(0.01, -0.02, 0.03))
        u, _ = state()
        w = u.sc[1].ω
        CH.update_control!(m, u, nothing, 0.0, 1)
        @test m.held_torque_body ≈ cross(w, J * w) atol=1e-15
        @test m.held_wheel_torque_body ≈ cross(w, J * w + m.h_wheels_0) atol=1e-15
        @test m.ticks == 1 && m.last_update_s == 0.0 && m.held_dipole_am2 == Z3
        @test CH.control_wrench(m, SM.StateSample(POS, VEL, 1.0; spacecraft_index=1), nothing, 0.0) == (Z3, m.held_torque_body)
        @test CH.control_wrench(m, SM.StateSample(POS, VEL, 1.0; spacecraft_index=2), nothing, 0.0) == (Z3, Z3)
    end

    @testset "attitude error and rate error: PD law, integral, wheel bookkeeping" begin
        m = model()
        theta = 0.2
        u, _ = state(theta=theta, w_extra=SVector(0.01, 0.0, 0.0))
        w = u.sc[1].ω
        CH.update_control!(m, u, nothing, 5.0, 1)
        # In the engine's convention this state is the body rotated by -theta about x, so qv_x = -sin(theta/2)
        # and the negative gain kq gives a restoring torque along +x.
        qv_x = -sin(theta / 2); qs = cos(theta / 2)
        pid1 = m.held_torque_body - cross(w, J * w)
        # x: kw wrel + kq qv qs, with wrel = (0.01, 0, 0); other axes untouched
        @test pid1[1] ≈ -2.0 * 0.01 + (-1.0) * qv_x * qs atol=1e-9           # kw wrel + kq qv qs, signed
        @test pid1[1] + 2.0 * 0.01 > 0.0                                      # the attitude term restores (opposes the error)
        @test abs(pid1[2]) < 1e-9 && abs(pid1[3]) < 1e-9
        @test m.ierr == m.ierr_0                       # the first tick has no dt
        tw1 = m.held_wheel_torque_body
        CH.update_control!(m, u, nothing, 7.0, 1)      # same state, 2 s later
        @test m.h_wheels ≈ m.h_wheels_0 - tw1 * 2.0 atol=1e-15
        @test isapprox(m.ierr[1], qv_x * 2.0; atol=1e-9)                      # ierr integrates qv, with its sign
        @test isapprox(m.ierr[2:3], [0.0, 0.0]; atol=1e-9)
        @test m.ticks == 2 && length(m.log_t) == 2 && m.log_h_wheels[2] == m.h_wheels
    end

    @testset "target schedule: the last time not after t holds" begin
        qa = SVector(0.0, 0.0, 0.0, 1.0); qb = SVector(sin(0.1), 0.0, 0.0, cos(0.1))
        m = model(target_times_s=[0.0, 10.0], target_q_lb=[qa, qb])
        @test CH._target_at(m, -1.0) == qa && CH._target_at(m, 9.99) == qa
        @test CH._target_at(m, 10.0) ≈ qb && CH._target_at(m, 100.0) ≈ qb
        @test_throws ArgumentError model(target_times_s=[1.0, 0.0], target_q_lb=[qa, qb])
    end

    @testset "momentum manager: rod torque is the part of k_mm (h_bias - h) perpendicular to B" begin
        k = 0.02
        h = SVector(0.0, 0.0, 0.01); hb = SVector(0.001, 0.0, 0.0)
        for b in (SVector(3e-5, 0.0, 0.0), SVector(0.0, 0.0, 3e-5), SVector(1e-5, -2e-5, 3e-5))
            tau_rod, dip = CH._unloading_rod_torque(k, h, hb, b, Inf)
            tmm = k * (hb - h)
            @test tau_rod ≈ tmm - dot(tmm, b) / dot(b, b) * b atol=1e-15
            @test abs(dot(tau_rod, b)) < 1e-12 * norm(tau_rod) * norm(b) + 1e-30
            @test cross(dip, b) ≈ tau_rod atol=1e-15
        end
        # the dipole limit scales the torque
        tau_rod, dip = CH._unloading_rod_torque(k, h, hb, SVector(1e-5, -2e-5, 3e-5), Inf)
        lim = 0.25 * norm(dip)
        tau_l, dip_l = CH._unloading_rod_torque(k, h, hb, SVector(1e-5, -2e-5, 3e-5), lim)
        @test norm(dip_l) ≈ lim && tau_l ≈ 0.25 * tau_rod
        @test CH._unloading_rod_torque(k, h, hb, Z3, Inf) == (Z3, Z3)
    end

    @testset "momentum manager inside the controller: wheel torque = tau - rod" begin
        b = SVector(3e-5, 0.0, 0.0)                    # body field along x
        m = model(h_wheels_0=SVector(0.0, 0.0, 0.01), k_mm=0.02, b_field_body=(t, r, q) -> b)
        u, _ = state()
        w = u.sc[1].ω
        CH.update_control!(m, u, nothing, 0.0, 1)
        tmm = 0.02 * (Z3 - SVector(0.0, 0.0, 0.01))
        rod = tmm - dot(tmm, b) / dot(b, b) * b
        @test rod ≈ tmm                                 # z momentum is perpendicular to B
        @test m.held_wheel_torque_body ≈ cross(w, J * w + m.h_wheels_0) - rod atol=1e-15
        @test m.held_torque_body ≈ cross(w, J * w) atol=1e-15
        @test norm(m.held_dipole_am2) > 0.0
        # field along z: the along-field momentum is unreachable, no rod torque
        mz = model(h_wheels_0=SVector(0.0, 0.0, 0.01), k_mm=0.02, b_field_body=(t, r, q) -> SVector(0.0, 0.0, 3e-5))
        CH.update_control!(mz, u, nothing, 0.0, 1)
        @test mz.held_dipole_am2 == Z3
        @test_throws ArgumentError model(k_mm=0.02)                       # no field source
        @test_throws ArgumentError model(k_mm=-1.0, b_field_body=(t, r, q) -> Z3)
    end

    @testset "thruster unloading: sign, clamp, validation, impulse" begin
        h0 = SVector(0.01, -0.02, 0.03); hb = SVector(0.001, 0.0, 0.0)
        u, _ = state()
        m = model(h_wheels_0=h0, h_bias=hb, k_mm=0.02, unloading_actuator=:thrusters)   # no field source
        CH.update_control!(m, u, nothing, 0.0, 1)
        w = u.sc[1].ω
        unload = cross(w, J * w + h0) - m.held_wheel_torque_body
        @test unload ≈ 0.02 * (hb - h0) atol=1e-15
        @test all(sign.(unload) .== sign.(hb - h0)) && m.held_dipole_am2 == Z3
        @test m.held_torque_body ≈ cross(w, J * w) atol=1e-15
        @test m.unload_impulse_nms == 0.0 && m.held_unload_torque_body ≈ unload   # tick 1 adds nothing
        impulse = 0.0
        for k in 1:3
            impulse += norm(m.held_unload_torque_body) * 10.0     # the torque held over the interval just ending
            CH.update_control!(m, u, nothing, 10.0 * k, 1)
            @test m.unload_impulse_nms ≈ impulse atol=1e-18
        end
        @test norm(m.h_wheels) < norm(h0)
        @test impulse > 0.0
        @test model(h_wheels_0=h0, k_mm=0.02, b_field_body=(t, r, q) -> SVector(3e-5, 0.0, 0.0)).held_unload_torque_body == Z3

        lim = 1e-4
        mc = model(h_wheels_0=h0, h_bias=hb, k_mm=0.02, unloading_actuator=:thrusters, thruster_torque_max_nm=lim)
        CH.update_control!(mc, u, nothing, 0.0, 1)
        unload_c = cross(w, J * w + h0) - mc.held_wheel_torque_body
        @test all(abs.(unload_c) .<= lim + 1e-18) && maximum(abs.(unload_c)) ≈ lim

        @test_throws ArgumentError model(unloading_actuator=:magic)
        @test_throws ArgumentError model(unloading_actuator=:thrusters, thruster_torque_max_nm=0.0)
        @test_throws ArgumentError model(unloading_actuator=:thrusters, thruster_torque_max_nm=NaN)
        @test_throws ArgumentError model(k_mm=0.02, unloading_actuator=:rods)
        @test model(k_mm=0.02, unloading_actuator=:thrusters) isa CH.QuaternionPIDAttitudeControlModel

        # the impulse survives a checkpoint and is cleared at run start
        fresh = model(k_mm=0.02, unloading_actuator=:thrusters)
        L.restore_checkpoint_state!(fresh, L.checkpoint_state(m))
        @test fresh.unload_impulse_nms == m.unload_impulse_nms
        L.initialize_control!(m, nothing, nothing, 0.0)
        @test m.unload_impulse_nms == 0.0
    end

    @testset "lifecycle: run start, checkpoint, binding, scope" begin
        m = model(h_wheels_0=SVector(0.1, 0.0, 0.0), ierr_0=SVector(0.0, 0.0, 0.5))
        u, _ = state(theta=0.1)
        CH.update_control!(m, u, nothing, 0.0, 1); CH.update_control!(m, u, nothing, 1.0, 1)
        @test m.h_wheels != m.h_wheels_0 && m.ierr != m.ierr_0
        data = deserialize(let io = IOBuffer(); serialize(io, L.checkpoint_state(m)); seekstart(io); io end)
        fresh = model(h_wheels_0=SVector(0.1, 0.0, 0.0), ierr_0=SVector(0.0, 0.0, 0.5))
        L.restore_checkpoint_state!(fresh, data)
        @test CH._quat_pid_run_state(fresh) == CH._quat_pid_run_state(m)
        L.initialize_control!(m, nothing, nothing, 0.0)
        @test m.h_wheels == m.h_wheels_0 && m.ierr == m.ierr_0 && m.ticks == 0 && !m.initialized && isempty(m.log_t)
        b = L.bind_spacecraft(m, 2)
        @test b.spacecraft_index == 2 && b.log_t !== m.log_t && m.spacecraft_index == 1
        @test L.bind_spacecraft(m, 1) === m
        @test SpaceAGORA.spacecraft_scope(b) == SpaceAGORA.BoundSpacecraft((2,))
        CH.update_control!(b, u, nothing, 0.0, 1)       # another spacecraft's tick: ignored
        @test b.ticks == 0
    end

    @testset "a gap in the ticks is not integrated, and a released command is zero" begin
        u, _ = state(theta=0.2, w_extra=SVector(0.01, 0.0, 0.0))
        started() = (m = model(); SpaceAGORA.gnc_clock_started!(m, 1.0, 0.0); m)
        regular, gap = started(), started()
        for m in (regular, gap)
            CH.update_control!(m, u, nothing, 0.0, 1)
            CH.update_control!(m, u, nothing, 1.0, 1)
        end
        h, ierr = gap.h_wheels, gap.ierr
        @test norm(gap.held_wheel_torque_body) > 0 && norm(ierr) > 0
        CH.update_control!(regular, u, nothing, 2.0, 1)
        @test regular.h_wheels != h && regular.ierr != ierr          # a regular tick integrates
        CH.update_control!(gap, u, nothing, 1001.0, 1)                # 1000 periods later it does not
        @test gap.h_wheels == h && gap.ierr == ierr
        @test gap.last_update_s == 1001.0 && gap.ticks == 3
        CH.update_control!(gap, u, nothing, 1002.0, 1)                # and the next tick is regular again
        @test gap.h_wheels != h && gap.ierr != ierr

        SpaceAGORA.release_command!(gap, 1003.0, 2)                   # another spacecraft: nothing
        @test norm(gap.held_torque_body) > 0
        ierr = gap.ierr
        SpaceAGORA.release_command!(gap, 1003.0, 1)
        @test gap.held_torque_body == Z3 && gap.held_wheel_torque_body == Z3 && gap.held_unload_torque_body == Z3
        @test gap.held_dipole_am2 == Z3 && gap.ierr == ierr
        @test CH.control_wrench(gap, SM.StateSample(POS, VEL, 1.0; spacecraft_index=1), nothing, 1003.0) == (Z3, Z3)
    end

    @testset "coast gains: the gain set follows the atmosphere, a coast tick integrates" begin
        coast = (kw=[-0.2, -0.3, -0.4], kq=[-0.1, -0.2, -0.3], ki=[-0.01, -0.02, -0.03])
        u, _ = state(theta=0.2, w_extra=SVector(0.01, 0.0, 0.0))
        started(; kwargs...) = (c = model(; kwargs...); SpaceAGORA.gnc_clock_started!(c, 1.0, 0.0); c)
        torque(m) = (CH.update_control!(m, u, nothing, 0.0, 1); m.held_torque_body)
        main_torque = torque(started())
        m = started(coast_gains=coast, coast_period_s=10.0)
        @test !m.coasting && torque(m) == main_torque
        L.atmosphere_transition!(m, nothing, nothing, 5.0, 2, false)    # another spacecraft: nothing
        @test !m.coasting
        L.atmosphere_transition!(m, nothing, nothing, 5.0, 1, false)
        @test m.coasting
        m.ierr, m.initialized = SVector(0.0, 0.0, 0.0), false
        coast_torque = torque(m)
        @test coast_torque != main_torque && norm(coast_torque) < norm(main_torque)
        @test CH._quat_pid_run_state(m).coasting
        L.atmosphere_transition!(m, nothing, nothing, 6.0, 1, true)
        @test !m.coasting
        L.atmosphere_transition!(m, nothing, nothing, 7.0, 1, false)
        fresh = started(coast_gains=coast, coast_period_s=10.0)
        L.restore_checkpoint_state!(fresh, L.checkpoint_state(m))
        @test fresh.coasting

        # A tick one coast period after the previous one integrates; a longer gap does not.
        CH.update_control!(m, u, nothing, 10.0, 1)
        h, ierr = m.h_wheels, m.ierr
        CH.update_control!(m, u, nothing, 20.0, 1)
        @test m.h_wheels != h && m.ierr != ierr
        h, ierr = m.h_wheels, m.ierr
        CH.update_control!(m, u, nothing, 1000.0, 1)
        @test m.h_wheels == h && m.ierr == ierr

        # Without coast gains the model ignores a crossing, and rejects an unusable configuration.
        plain = started()
        L.atmosphere_transition!(plain, nothing, nothing, 5.0, 1, false)
        @test !plain.coasting && torque(plain) == main_torque
        @test_throws ArgumentError model(coast_gains=coast)
        @test_throws ArgumentError model(coast_gains=(kw=[NaN, 0, 0], kq=[0, 0, 0], ki=[0, 0, 0]), coast_period_s=10.0)
    end

    @testset "coast gains: an optional coast unloading gain" begin
        coast = (kw=[-0.2, -0.3, -0.4], kq=[-0.1, -0.2, -0.3], ki=[-0.01, -0.02, -0.03])
        u, _ = state(theta=0.2)
        thr(; kwargs...) = model(; h_wheels_0=SVector(10.0, -5.0, 1.0), k_mm=0.3, unloading_actuator=:thrusters,
            coast_period_s=10.0, kwargs...)
        unload(m) = (CH.update_control!(m, u, nothing, 0.0, 1); m.held_unload_torque_body)
        main = thr(coast_gains=coast)
        @test unload(main) ≈ 0.3 * SVector(-10.0, 5.0, -1.0)                 # in the pass: k_mm
        slow = thr(coast_gains=merge(coast, (k_mm=0.03,)))
        @test unload(slow) ≈ 0.3 * SVector(-10.0, 5.0, -1.0)                 # still in the pass
        L.atmosphere_transition!(slow, nothing, nothing, 5.0, 1, false)
        slow.initialized = false
        @test unload(slow) ≈ 0.03 * SVector(-10.0, 5.0, -1.0)                # on the coast: the coast k_mm
        L.atmosphere_transition!(main, nothing, nothing, 5.0, 1, false)
        main.initialized = false
        @test unload(main) ≈ 0.3 * SVector(-10.0, 5.0, -1.0)                 # no coast k_mm: k_mm on the coast too
        @test_throws ArgumentError thr(coast_gains=merge(coast, (k_mm=-1.0,)))
        @test_throws ArgumentError thr(coast_gains=merge(coast, (k_mm=0.0,)))
    end

    @testset "controllers of different spacecraft tick as one group" begin
        CB = SM.SimulationCallbacks
        make(coast) = [CH.QuaternionPIDAttitudeControlModel(spacecraft_index=k, inertia=SMatrix{3, 3, Float64, 9}(
            SM.Link(root=true, m=100.0, ref_area=2.0).inertia), kw=fill(-4.0, 3), kq=fill(-1.0 - 0.1k, 3), ki=fill(-0.01, 3),
            k_mm=0.02, b_field_body=(t, r, q) -> SVector(2.0e-5, 1.0e-5, -3.0e-5);
            coast...) for k in 1:12]
        function final_state(grouped, coast)
            ctls = make(coast)
            cfg = C._fixture_configuration(spacecraft_count=12, control=Tuple(ctls), mission_time_s=30.0, control_rate_s=1.0)
            if !isempty(coast)   # gated, ticking every 3 s outside the atmosphere, which this run never enters
                cfg = SM.SimConfig._with_configuration(cfg; control_model=SM.ControlModel(control_effectors=Tuple(ctls),
                    control_rates=fill(1.0, 12), control_gates=fill(:in_atmosphere, 12), control_coast_periods=fill(3.0, 12)))
            end
            CB._GROUP_PERIODIC_CONTROL[] = grouped
            try
                # Threshold 2 makes the parallel policy thread the (model, spacecraft) pairs.
                sol = withenv("SPACEAGORA_CONTROL_CALLBACK_THREAD_THRESHOLD" => "2") do
                    SpaceAGORA.run_simulation(cfg; return_solution=true, isolate_state=false)
                end
                return sol.u[end], [(c.h_wheels, c.ierr, c.ticks) for c in ctls], length(CB.get_control_callbacks(12, cfg))
            finally
                CB._GROUP_PERIODIC_CONTROL[] = true
            end
        end
        coast = (coast_gains=(kw=fill(-0.5, 3), kq=fill(-0.1, 3), ki=fill(-0.001, 3)), coast_period_s=3.0)
        for (name, c, min_ticks) in (("ungated", (;), 25), ("gated, coasting", coast, 9))
            grouped, ungrouped = final_state(true, c), final_state(false, c)
            @test grouped[3] == 1 && ungrouped[3] == 12            # one callback for the twelve controllers
            @test all(t -> t[3] >= min_ticks, grouped[2])
            @test grouped[2] == ungrouped[2]
            @test grouped[1] == ungrouped[1]                       # bit-identical final state
        end
    end

    @testset "closed-loop smoke: a 107 degree offset is removed" begin
        ctl = CH.QuaternionPIDAttitudeControlModel(inertia=SMatrix{3, 3, Float64, 9}(SM.Link(root=true, m=100.0, ref_area=2.0).inertia),
            kw=fill(-4.0, 3), kq=fill(-1.0, 3), ki=zeros(3), record_history=true)
        cfg = C._fixture_configuration(control=(ctl,), mission_time_s=200.0, control_rate_s=1.0)
        sol = SpaceAGORA.run_simulation(cfg; return_solution=true, isolate_state=false)
        function err_deg(s)
            pos, vel, q = SVector{3}(s.sc[1].pos), SVector{3}(s.sc[1].vel), SVector{4}(s.sc[1].q)
            q_e = SM.QuaternionMath.lvlh_error_quaternion(pos, vel, SVector{4, Float64}(q / norm(q)), SVector(0.0, 0.0, 0.0, 1.0))[1]
            return 2 * rad2deg(acos(clamp(q_e[4], -1, 1)))
        end
        @test err_deg(sol(0.0)) > 10.0
        @test err_deg(sol(200.0)) < 0.01
        @test ctl.ticks > 150 && length(ctl.log_t) == ctl.ticks
    end
end
end # module
