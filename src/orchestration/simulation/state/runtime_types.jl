
module ConfigTypes
using ...ContactLoadServices: ContactRunState
using ..SpacecraftModels: SpacecraftModel
using ..ArticulatedBody: ArticulatedRuntime
using ..CompliantAttachmentDynamics: AttachmentRuntime
using ..SimConfig: SimulationConfiguration
using ..EnvironmentModels: GRAMAtmosphereModel, GRAMAtmosphereModelSurrogate
using ..LegacyModelCodes:
    LegacyGravityModelCode,
    LegacyDensityModelCode,
    LegacyAerodynamicModelCode,
    LegacyThermalModelCode,
    LegacyThrustControlCode,
    LegacyGravityConstant,
    LegacyDensityConstant,
    LegacyAeroCdClConstant,
    LegacyThermalConvectiveRadiative,
    LegacyThrustNone,
    _compat_enum_parse
using ..CommandTypes: PropulsiveManeuverCommand, PropulsiveBurnPlan
using ..EffectorSampling: StateSample
using StaticArrays
using AstroTime
using OrdinaryDiffEq
using Reexport

export Initial_condition, Aerodynamics, Engines, Model, Cnf, Solution, ODEParams, IntermediateSolution, Mission, InitialParameters
export SaveCache, SaveData
export SRPSunEphemerisCache, NBodyEphemerisCache, PlanetFrameEphemerisCache, SpiceRuntimeCounters, SpiceRhsMemo
export GramTrackCache, VacuumPredictedGRAMCache, DensityQueryMemo, GramDensityPerturbationState, AeroScratchWorkspace, NBodyScratchWorkspace, HarmonicsScratchWorkspace
export PolicyDecisionEnvConfig, GramTrackCacheConfig, CallbackEnvConfig, RhsPlanEnvConfig, RhsRegionTuner, SpinBarrierTuner
export AbstractPolicyContext
export GNCScopeSlot, GNCRunScopes
export RhsEffectorDecision, RhsExecutionPlan
    @kwdef struct Mission
        e::Int64 = 0
        d::Int64 = 0
        l::Int64 = 0
        a::Int64 = 0
        planet::Int64 = 0
    end

    @kwdef struct InitialParameters
        M::Mission = Mission()
        gm::LegacyGravityModelCode = LegacyGravityConstant
        dm::LegacyDensityModelCode = LegacyDensityConstant
        wm::Int64 = 0
        am::LegacyAerodynamicModelCode = LegacyAeroCdClConstant
        tm::LegacyThermalModelCode = LegacyThermalConvectiveRadiative
        cm::Int64 = 0
        tc::LegacyThrustControlCode = LegacyThrustNone
        mc::Int64 = 0
    end

    # Backward-compatible constructor for legacy integer-coded callers.
    function InitialParameters(
        M::Mission,
        gm::Union{LegacyGravityModelCode, Integer},
        dm::Union{LegacyDensityModelCode, Integer},
        wm::Integer,
        am::Union{LegacyAerodynamicModelCode, Integer},
        tm::Union{LegacyThermalModelCode, Integer},
        cm::Integer,
        tc::Union{LegacyThrustControlCode, Integer},
        mc::Integer
    )
        return InitialParameters(
            M=M,
            gm=_compat_enum_parse(LegacyGravityModelCode, gm),
            dm=_compat_enum_parse(LegacyDensityModelCode, dm),
            wm=Int64(wm),
            am=_compat_enum_parse(LegacyAerodynamicModelCode, am),
            tm=_compat_enum_parse(LegacyThermalModelCode, tm),
            cm=Int64(cm),
            tc=_compat_enum_parse(LegacyThrustControlCode, tc),
            mc=Int64(mc)
        )
    end

    # @kwdef mutable struct Planet
    #     Rp_e::Float64 = 0.0
    #     Rp_p::Float64 = 0.0
    #     Rp_m::Float64 = 0.0
    #     mass::Float64  = 0.0
    #     p::Float64 = 0.0
    #     k::Float64 = 0.0
    #     ω::Vector{Float64} = [0.0, 0.0, 0.0]
    #     g_ref::Float64 = 0.0
    #     ρ_ref::Float64 = 0.0
    #     h_ref::Float64 = 0.0
    #     H::Float64 = 0.0
    #     R::Float64 = 0.0
    #     γ::Float64 = 0.0
    #     T::Float64 = 0.0
    #     J2::Float64 = 0.0
    #     μ::Float64 = 0.0
    #     μ_fluid::Float64 = 0.0
    #     Lz::Float64 = 0.0
    #     α::Float64 = 0.0
    #     δ::Float64 = 0.0
    #     inertial_frame::Symbol = :J2000
    #     L_PI::MMatrix{3, 3, Float64} = MMatrix{3, 3, Float64}([0.0 0.0 0.0; 0.0 0.0 0.0; 0.0 0.0 0.0])
    #     Clm::Matrix{Float64} = [0.0 0.0 0.0; 0.0 0.0 0.0; 0.0 0.0 0.0]
    #     Slm::Matrix{Float64} = [0.0 0.0 0.0; 0.0 0.0 0.0; 0.0 0.0 0.0]
    #     Clm_topo::Matrix{Float64} = [0.0 0.0 0.0; 0.0 0.0 0.0; 0.0 0.0 0.0]
    #     Slm_topo::Matrix{Float64} = [0.0 0.0 0.0; 0.0 0.0 0.0; 0.0 0.0 0.0]
    #     name::String = ""
    #     A_grav::Matrix{Float64} = [0.0 0.0 0.0; 0.0 0.0 0.0; 0.0 0.0 0.0]
    #     A_topo::Matrix{Float64} = [0.0 0.0 0.0; 0.0 0.0 0.0; 0.0 0.0 0.0]
    #     VR01::Matrix{Float64} = [0.0 0.0 0.0; 0.0 0.0 0.0; 0.0 0.0 0.0]
    #     VR11::Matrix{Float64} = [0.0 0.0 0.0; 0.0 0.0 0.0; 0.0 0.0 0.0]
    #     N1::Matrix{Float64} = [0.0 0.0 0.0; 0.0 0.0 0.0; 0.0 0.0 0.0]
    #     N2::Matrix{Float64} = [0.0 0.0 0.0; 0.0 0.0 0.0; 0.0 0.0 0.0]
    #     A::Matrix{Float64} = [0.0 0.0 0.0; 0.0 0.0 0.0; 0.0 0.0 0.0]
    #     Re::Vector{Float64} = [0.0, 0.0, 0.0]
    #     Im::Vector{Float64} = [0.0, 0.0, 0.0]
    #     polyfit_coeffs::Vector{Float64} = [0.0, 0.0, 0.0]
    #     topography_function::Function = (args, Clm, Slm, latitude, longitude) -> 0.0
    # end

    @kwdef mutable struct Aerodynamics
        δ::Float64 = 0.0
        α::Float64 = 0.0
        thermal_accomodation_factor::Float64 = 0.0
        reflection_coefficient::Float64 = 0.0
        thermal_contact::Float64 = 0.0
        heat_rate_limit::Float64 = 0.0
        heat_load_limit::Float64 = 0.0
    end

    # Thermal

    @kwdef mutable struct Engines
        ϕ::Float64 = 0.0
        g_e::Float64 = 0.0
        T::Float64 = 0.0
        Isp::Float64 = 0.0
    end

    @kwdef struct Initial_condition
        a::Float64 = 0.0
        e::Float64 = 0.0
        i::Float64 = 0.0
        Ω::Float64 = 0.0
        ω::Float64 = 0.0
        vi::Float64 = 0.0
        m::Float64 = 0.0
        year::Int64 = 0
        month::Int64 = 0
        day::Int64 = 0
        hour::Int64 = 0
        minute::Int64 = 0
        second::Float64 = 0.0
        time_rot::Float64 = 0.0
        el_time::Float64 = 0.0 # Elapsed time in seconds
        DateTimeIC::Epoch = from_utc(2000, 1, 1, 12, 0, 0)
        DateTimeJ2000::Epoch = from_utc(2000, 1, 1, 12, 0, 0)
    end

    @kwdef struct Model 
        body::SpacecraftModel = SpacecraftModel()
        aerodynamics::Aerodynamics = Aerodynamics()
        engines::Engines = Engines()
        initial_condition::Initial_condition = Initial_condition()
    end

    # Struct to store simulation results at each time step
    @kwdef struct IntermediateSolution
        time::Float64 = 0.0
        year::Int64 = 2000
        month::Int64 = 1
        day::Int64 = 1
        hour::Int64 = 12
        minute::Int64 = 0
        second::Float64 = 0.0
        number_of_passage::Int64 = 0
        pos_ii::SVector{3,Float64} = SVector{3,Float64}(0.0, 0.0, 0.0) # Inertial position vector
        pos_ii_mag::Float64 = 0.0
        vel_ii::SVector{3,Float64} = SVector{3,Float64}(0.0, 0.0, 0.0) # Inertial velocity vector
        vel_ii_mag::Float64 = 0.0
        pos_pp::SVector{3,Float64} = SVector{3,Float64}(0.0, 0.0, 0.0) # Planet-relative position vector
        pos_pp_mag::Float64 = 0.0
        vel_pp::SVector{3,Float64} = SVector{3,Float64}(0.0, 0.0, 0.0) # Planet-relative velocity vector
        vel_pp_mag::Float64 = 0.0
        oe::SVector{6,Float64} = SVector{6,Float64}(0.0, 0.0, 0.0, 0.0, 0.0, 0.0) # Orbital elements
        lat::Float64 = 0.0
        lon::Float64 = 0.0
        alt::Float64 = 0.0
        γ_ii::Float64 = 0.0 # Inertial flight path angle
        γ_pp::Float64 = 0.0 # Planet-relative flight path angle
        h_ii::SVector{3,Float64} = SVector{3,Float64}(0.0, 0.0, 0.0) # Inertial angular momentum vector
        h_ii_mag::Float64 = 0.0
        h_pp::SVector{3,Float64} = SVector{3,Float64}(0.0, 0.0, 0.0) # Planet-relative angular momentum vector
        h_pp_mag::Float64 = 0.0
        uD::SVector{3,Float64} = SVector{3,Float64}(0.0, 0.0, 0.0)
        uE::SVector{3,Float64} = SVector{3,Float64}(0.0, 0.0, 0.0)
        uN::SVector{3,Float64} = SVector{3,Float64}(0.0, 0.0, 0.0)
        vN::Float64 = 0.0
        vE::Float64 = 0.0
        azi_pp::Float64 = 0.0
        ρ::Float64 = 0.0
        T::Float64 = 0.0
        p::Float64 = 0.0
        wind::SVector{3,Float64} = SVector{3,Float64}(0.0, 0.0, 0.0)
        cL::Float64 = 0.0
        cD::Float64 = 0.0
        S::Float64 = 0.0 # Molecular speed ratio
        mass::Float64 = 0.0
        T_r::Float64 = 0.0 # Not sure what this is, seem to only be set to 0 in complete passage
        dynamic_pressure::Float64 = 0.0
        gravity_ii::SVector{3,Float64} = SVector{3,Float64}(0.0, 0.0, 0.0)
        drag_ii::SVector{3,Float64} = SVector{3,Float64}(0.0, 0.0, 0.0)
        drag_pp::SVector{3,Float64} = SVector{3,Float64}(0.0, 0.0, 0.0)
        lift_ii::SVector{3,Float64} = SVector{3,Float64}(0.0, 0.0, 0.0)
        lift_pp::SVector{3,Float64} = SVector{3,Float64}(0.0, 0.0, 0.0)
        force_ii::SVector{3,Float64} = SVector{3,Float64}(0.0, 0.0, 0.0)
        τ_body::SVector{3,Float64} = SVector{3,Float64}(0.0, 0.0, 0.0)
        energy::Float64 = 0.0
        MC_index::Int64 = 0
        drag_state::Int64 = 0
        quaternion::SVector{4,Float64} = SVector{4,Float64}(0.0, 0.0, 0.0, 0.0)
        ω::SVector{3,Float64} = SVector{3,Float64}(0.0, 0.0, 0.0)
        α_control::Float64 = 0.0 # Angle of attack control, should probably move to another struct for control results
        inertia_tensor::SVector{9, Float64} = SVector{9, Float64}(zeros(9)) # inertia tensor components
        τ_rw::SVector{3,Float64} = SVector{3,Float64}(0.0, 0.0, 0.0) # total torque applied by all reaction wheels, move to another struct for control results
        α::Vector{Float64} = zeros(3) # Angle of attack
        β::Vector{Float64} = zeros(3) # Sideslip angle
        heat_rate::Vector{Float64} = [0.0, 0.0, 0.0]
        heat_load::Vector{Float64} = [0.0, 0.0, 0.0]
        rw_h::Vector{Float64} = [0.0, 0.0, 0.0] # angular momentum magnitudes of each reaction wheel, move to another struct for control results
        rw_τ::Vector{Float64} = [0.0, 0.0, 0.0] # torque magnitude applied by each reaction wheel, move to another struct for control results
        thruster_forces::Vector{Float64} = [0.0, 0.0, 0.0, 0.0] # forces applied by each thruster, move to another struct for control results
    end

    @kwdef mutable struct Cnf
        impact::Bool = false
        altitude_periapsis::Vector{Float64} = []
        latitude_periapsis::Vector{Float64} = []
        longitude_periapsis::Vector{Float64} = []
        max_heatrate::Vector{Float64} = []
        solution_intermediate::Vector{IntermediateSolution} = []
        atmospheric_data::Dict{String,Float64} = Dict()
        previous_atmospheric_data::Dict{String,Float64} = Dict()
        drag_state::Bool = false
        ascending_phase::Bool = false
        evaluate_switch_heat_load::Bool = false
        security_mode::Bool = false
        time_IEI::Float64 = 0.0
        time_OEI::Float64 = 0.0
        time_switch_1::Float64 = 0.0
        time_switch_2::Float64 = 0.0
        state_inner_boundary_atmosphere::Vector{Float64} = []
        count_aerobraking::Int64 = 0
        count_dori::Int64 = 0
        count_phase::Int64 = 0
        count_numberofpassage::Int64 = 0
        count_overcome_hr::Int64 = 0
        counter_random::Int64 = 0
        save_index_heat::Int64 = 0
        index_warning_alt::Int64 = 0
        index_warning_flow::Int64 = 0
        index_Mars_Gram_call::Int64 = 0
        index_MonteCarlo::Int64 = 1
        index_propellant_mass::Int64 = 1
        T_w::Float64 = 4.0
        Δv_man::Float64 = 0.0
        closed_form_solution_off::Int64 = 1
        α::Float64 = pi/2
        α_past::Float64 = pi/2
        raise_man_orbit::Vector{Float64} = []
        lower_man_orbit::Vector{Float64} = []
        et::Float64 = 0.0

        # Results to delete
        periapsis_list::Vector{Float64} = []
        Δv_list::Vector{Float64} = []
        orbit_number_list::Vector{Int64} = []
        heat_load_past::Vector{Float64} = []
        heat_load_ppast::Vector{Float64} = []
        state_flesh1::Vector{Vector{Float64}} = [[]]
        α_list::Vector{Float64} = []
        initial_position_closed_form::SVector{7,Float64} = SVector{7,Float64}(0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
        continue_simulation::Bool = true
        timer_revaluation::Float64 = 0.0
        MarsGram_recall::Int64 = 0
        heat_rate_prev::Vector{Float64} = []
        sensible_loads::Bool = false
        counter_integrator::Int64 = 0
        prev_step_integrator::Float64 = 0.0
        initial_time_saved::Float64 = 0.0
        prev_timestep::Float64 = 0.0
        ω_wheel_derivatives::Vector{Vector{Float64}} = []

        # Extra variables missing in python version
        counter::Int64 = 0
        heat_rate_limit::Float64 = 0.0
        time_OP::Float64 = 0.0
        time_IP::Float64 = 0.0
        Gram_justrecalled::Int64 = 0
        Gram_directory::String = ""
        heat_rate_list::Vector{Float64} = []
        stop_simulation::Bool = false
        results_save::Int64 = 0
        count_eventfirststep::Int64 = 0
        eventfirststep_periapsis::Int64 = 0
        count_eventsecondstep::Int64 = 0
        count_reached_EI::Int64 = 0
        count_reached_AE::Int64 = 0
        count_out_drag_passage::Int64 = 0
        count_in_drag_passage::Int64 = 0
        count_in_drag_passage_nt::Int64 = 0
        count_apoapsispoint::Int64 = 0
        count_periapsispoint::Int64 = 0
        count_impact::Int64 = 0
        count_apoapsisgreaterperiapsis::Int64 = 0
        count_stop_firing::Int64 = 0
        count_guidance::Int64 = 0
        count_heat_rate_check::Int64 = 0
        count_heat_load_check_exit::Int64 = 0
        count_final_entry_altitude_reached::Int64 = 0
        time_termination::Bool = false
        t_out_drag_passage::Float64 = 0.0
        t_time_switch_func::Vector{Float64} = []
        t_time_switch_targ::Vector{Float64} = []
        ts_targ_1::Float64 = 0.0
        ts_targ_2::Float64 = 0.0
        
        prob::ODEProblem = ODEProblem((u, p, t) -> u, [0.0], (0.0, 1.0))
        prob_set::Bool = false
        P::Matrix{Float64} = zeros(3,3)

        DU::Float64 = 0.0
        TU::Float64 = 0.0
        MU::Float64 = 0.0   

        targeting::Int64 = 0
        Vf::Float64 = 0.0
        hf::Float64 = 0.0
        γf::Float64 = 0.0

        lambda_switch_list::Vector{Float64} = []
        time_switch_list::Vector{Float64} = []
        time_list::Vector{Float64} = []
        lamv_list::Vector{Float64} = []

        t_switch_targeting::Float64 = 0.0

        drag_pp::SVector{3,Float64} = SVector{3,Float64}(0.0, 0.0, 0.0)
        lift_pp::SVector{3,Float64} = SVector{3,Float64}(0.0, 0.0, 0.0)
        drag_ii::SVector{3,Float64} = SVector{3,Float64}(0.0, 0.0, 0.0)
        lift_ii::SVector{3,Float64} = SVector{3,Float64}(0.0, 0.0, 0.0)
        gravity_cent_ii::SVector{3,Float64} = SVector{3,Float64}(0.0, 0.0, 0.0)
        gravity_nbody_ii::SVector{3,Float64} = SVector{3,Float64}(0.0, 0.0, 0.0)
        gravity_harmonics_ii::SVector{3,Float64} = SVector{3,Float64}(0.0, 0.0, 0.0)

        CL_current::Float64 = 0.0
        CD_current::Float64 = 0.0

        vel_pp_rw::SVector{3,Float64} = SVector{3,Float64}(0.0, 0.0, 0.0)

        β_body::Vector{Float64} = []
        α_body::Vector{Float64} = []

        T_p::Float64 = 0.0
        S::Float64 = 0.0
        q::Float64 = 0.0
        rot_body_to_inertial::Matrix{Float64} = zeros(3,3)
    end

    # cnf = Cnf()

    @kwdef mutable struct Controller
        guidance_t_eval::Vector{Float64} = []
        count_controller::Int64 = 1
        count_prev_controller::Int64 = 0
        stored_state::Int64 = 1
        prev_time::Float64 = 0.0
        t::Float64 = 0.0
    end

    # controller = Controller()

    @kwdef mutable struct Orientation
        time::Vector{Float64} = []
        year::Vector{Float64} = []
        month::Vector{Float64} = []
        day::Vector{Float64} = []
        hour::Vector{Float64} = []
        minute::Vector{Float64} = []
        second::Vector{Float64} = []
        number_of_passage::Vector{Int64} = []
        pos_ii::Vector{Vector{Float64}} = [[], [], []]
        vel_ii::Vector{Vector{Float64}} = [[], [], []]
        pos_ii_mag::Vector{Float64} = []
        vel_ii_mag::Vector{Float64} = []
        quaternion::Vector{Vector{Float64}} = [[], [], [], []]
        ω::Vector{Vector{Float64}} = [[], [], []]
        pos_pp::Vector{Vector{Float64}} = [[], [], []]
        pos_pp_mag::Vector{Float64} = []
        vel_pp::Vector{Vector{Float64}} = [[], [], []]
        vel_pp_mag::Vector{Float64} = []
        oe::Vector{Vector{Float64}} = [[], [], [], [], [], []]
        lat::Vector{Float64} = []
        lon::Vector{Float64} = []
        alt::Vector{Float64} = []
        γ_ii::Vector{Float64} = []
        γ_pp::Vector{Float64} = []
        h_ii::Vector{Vector{Float64}} = [[], [], []]
        h_pp::Vector{Vector{Float64}} = [[], [], []]
        h_ii_mag::Vector{Float64} = []
        h_pp_mag::Vector{Float64} = []
        uD::Vector{Vector{Float64}} = [[], [], []]
        uE::Vector{Vector{Float64}} = [[], [], []]
        uN::Vector{Vector{Float64}} = [[], [], []]
        vN::Vector{Float64} = []
        vE::Vector{Float64} = []
        azi_pp::Vector{Float64} = []
    end

    @kwdef mutable struct Physical_properties
        ρ::Vector{Float64} = []
        T::Vector{Float64} = []
        p::Vector{Float64} = []
        wind::Vector{Vector{Float64}} = [[], [], []] 
        cL::Vector{Float64} = []
        cD::Vector{Float64} = []
        α::Vector{Vector{Float64}} = []
        β::Vector{Vector{Float64}} = []
        S::Vector{Float64} = []
        inertia_tensor::Vector{Vector{Float64}} = [[], [], [], [], [], [], [], [], []] # inertia tensor components
        α_control::Vector{Float64} = []
        rw_h::Vector{Vector{Float64}} = [] # angular momentum magnitudes of each reaction wheel
        rw_τ::Vector{Vector{Float64}} = [] # torque magnitude applied by each reaction wheel
        thruster_forces::Vector{Vector{Float64}} = [] # forces applied by each thruster
        τ_rw::Vector{Vector{Float64}} = [[], [], []] # total torque applied by all reaction wheels
    end

    @kwdef mutable struct Performance
        mass::Vector{Float64} = []
        heat_rate::Vector{Vector{Float64}} = []
        heat_load::Vector{Vector{Float64}} = []
        T_r::Vector{Float64} = []
        q::Vector{Float64} = []
    end

    @kwdef mutable struct Forces
        gravity_ii::Vector{Vector{Float64}} = [[], [], []]
        drag_pp::Vector{Vector{Float64}} = [[], [], []]
        drag_ii::Vector{Vector{Float64}} = [[], [], []]
        lift_pp::Vector{Vector{Float64}} = [[], [], []]
        lift_ii::Vector{Vector{Float64}} = [[], [], []]
        force_ii::Vector{Vector{Float64}} = [[], [], []]
        τ_body::Vector{Vector{Float64}} = [[], [], []] # total torque applied by all forces
        energy::Vector{Float64} = []
    end

    @kwdef mutable struct Simulation
        MC_seed::Vector{Int64} = []
        drag_passage::Vector{Int64} = []
        solution_states::Int64 = 0
    end

    @kwdef mutable struct Closed_form
        t_cf::Vector{Float64} = []
        h_cf::Vector{Float64} = []
        γ_cf::Vector{Float64} = []
        v_cf::Vector{Float64} = []
    end

    struct SRPSunEphemerisCache
        ets::Vector{Float64}
        positions_j2000_m::Vector{SVector{3, Float64}}
    end

    struct NBodyEphemerisCache
        primary_body_name::String
        body_query_names::Vector{String}
        body_index_by_name::Dict{String, Int}
        ets::Vector{Float64}
        positions_j2000_m::Matrix{SVector{3, Float64}}
    end

    struct PlanetFrameEphemerisCache
        ets::Vector{Float64}
        quaternions::Vector{SVector{4, Float64}}
    end

    @kwdef struct SpiceRuntimeCounters
        nbody_spkpos_runtime_calls::Base.Threads.Atomic{Int64} = Base.Threads.Atomic{Int64}(0)
        nbody_spkpos_cache_build_calls::Base.Threads.Atomic{Int64} = Base.Threads.Atomic{Int64}(0)
        srp_spkpos_runtime_calls::Base.Threads.Atomic{Int64} = Base.Threads.Atomic{Int64}(0)
        srp_spkpos_cache_build_calls::Base.Threads.Atomic{Int64} = Base.Threads.Atomic{Int64}(0)
        planet_pxform_runtime_calls::Base.Threads.Atomic{Int64} = Base.Threads.Atomic{Int64}(0)
        planet_pxform_cache_build_calls::Base.Threads.Atomic{Int64} = Base.Threads.Atomic{Int64}(0)
    end

    @kwdef mutable struct SpiceRhsMemo
        lock::ReentrantLock = ReentrantLock()
        et::Float64 = NaN
        primary_body_name::String = ""
        body_positions_j2000_m::Dict{String, SVector{3, Float64}} = Dict{String, SVector{3, Float64}}()
    end

    @kwdef mutable struct Solution
        orientation::Orientation = Orientation()
        physical_properties::Physical_properties = Physical_properties()
        performance::Performance = Performance()
        forces::Forces = Forces()
        simulation::Simulation = Simulation()
        closed_form::Closed_form = Closed_form()
    end

    mutable struct GramTrackCache
        valid::Bool
        t0::Float64
        t1::Float64
        index_hint::Int
        times::Vector{Float64}
        alts::Vector{Float64}
        lats::Vector{Float64}
        lons::Vector{Float64}
        rhos::Vector{Float64}
        Ts::Vector{Float64}
        winds::Vector{SVector{3, Float64}}
    end

    # Vacuum-predicted GRAM density cache.
    # Propagates a drag-free (two-body + J2) trajectory, samples the density model
    # at N evenly-spaced knots, and fits natural cubic splines to log(ρ) and T vs
    # time.  Subsequent density queries interpolate from the splines when the actual
    # trajectory stays within a configurable position deviation of the vacuum prediction.
    mutable struct VacuumPredictedGRAMCache
        valid::Bool
        t0::Float64                         # time of first spline knot
        t1::Float64                         # time of last spline knot
        h::Float64                          # uniform knot spacing in seconds
        log_rhos::Vector{Float64}           # log(ρ) at knots (spline a-coefficients)
        Ms_rho::Vector{Float64}             # natural cubic spline second derivatives for log(ρ)
        Ts::Vector{Float64}                 # temperature at knots
        Ms_T::Vector{Float64}              # natural cubic spline second derivatives for T
        winds::Vector{SVector{3, Float64}}  # wind vectors at knots (linear interpolation)
        vac_alts::Vector{Float64}           # vacuum-predicted altitude at each knot
        vac_positions::Vector{SVector{3, Float64}} # vacuum-predicted inertial position at each knot
    end

    # Last mean-density query of one satellite: the exact inputs of the native
    # query and its result. Immutable, so a reader that loads the slot once sees
    # a consistent record even if another task replaces the slot meanwhile.
    # `model` is compared by identity. See `_density_memoized` for the rules.
    struct DensityQueryMemo
        model::Any
        alt::Float64
        lat::Float64
        lon::Float64
        t::Float64
        wind::Bool
        rho::Float64
        T::Float64
        wind_vec::SVector{3, Float64}
    end

    # Opt-in GRAM perturbed-density state (SPACEAGORA_GRAM_DENSITY_PERTURBATION;
    # see SimulationCallbacks gram_density_perturbation.jl). `nothing` in the
    # SharedBuffers slot below -- the default -- leaves every density path exactly
    # as it was. When installed, the RHS multiplies GRAM's unperturbed mean
    # density (below the entry interface only) by a factor r drawn from a
    # SEPARATE GRAM instance per spacecraft (`walk_models`) that only the
    # per-accepted-step callback advances, so RHS stage evaluations never move
    # the walk.
    mutable struct GramDensityPerturbationState
        mode::Symbol                          # :step (A), :pass (B), :naive_rhs (negative control)
        ei_m::Float64                         # entry-interface altitude, m
        pass_dt_s::Float64                    # B: knot spacing, s
        pass_max_s::Float64                   # B: prediction horizon cap, s
        log_path::String                      # diagnostics CSV path ("" = no log)
        reseed::Bool                          # reseed each walk instance at every atmospheric entry
        base_seeds::Vector{Int}               # per-spacecraft recipe seed the per-pass seeds derive from
        walk_models::Vector{Any}              # per-spacecraft walk instance (A/B); empty for naive
        walk_calls::Vector{Int}               # walk-instance GRAM calls per spacecraft
        held_r::Vector{Float64}               # A: factor held since the last accepted step
        in_atm_prev::Vector{Bool}             # last accepted state was at or below EI
        pass_count::Vector{Int}               # EI down-crossings seen at accepted steps
        pass_active::Vector{Bool}             # B: an r(t) interpolant is live
        pass_t0::Vector{Float64}              # B: time of the first knot
        pass_r::Vector{Vector{Float64}}       # B: r at the knots
        pass_alt::Vector{Vector{Float64}}     # B: predicted altitude at the knots, m
        # Diagnostics, one row per walk sample (A), knot (B), applied factor at an
        # accepted step (B), or mean-instance read at an accepted step (naive).
        log_kind::Vector{Int8}                # 1 A-sample, 2 B-knot, 3 B-applied, 4 naive-read
        log_sat::Vector{Int}
        log_pass::Vector{Int}
        log_t::Vector{Float64}
        log_alt::Vector{Float64}
        log_r::Vector{Float64}
        log_sigma::Vector{Float64}            # GRAM densityStandardDeviation (fraction of mean)
        log_mean::Vector{Float64}             # GRAM mean density at the sample, kg/m^3
        log_aux::Vector{Float64}              # A/B: GRAM relativeStepSize; B-applied: predicted-minus-actual altitude, m
        # Run continuity across checkpoint segments (gram_density_perturbation.jl, `initialize`).
        owner::Any                            # the ODEParams this state is attached to (`nothing` until attached)
        t0::Float64                           # time of the solve that started this state
        last_t::Float64                       # last accepted-step time processed
        walk_fresh::Vector{Bool}              # the walk's next update is its first after a clone or a reseed
        held_dw::Vector{SVector{3, Float64}}  # A, wind_on: (perturbed - mean) wind (E, N, Up) held since the last accepted step
        wind_on::Bool                         # A: also disperse the wind, with the same hold
    end

    # Per-link results of the multibody aerodynamic wrench; summed in link order.
    struct AeroScratchWorkspace
        link_force::Vector{SVector{3, Float64}}
        link_drag::Vector{SVector{3, Float64}}
        link_lift::Vector{SVector{3, Float64}}
        link_cross::Vector{SVector{3, Float64}}
        link_cl_area::Vector{Float64}
        link_cd_area::Vector{Float64}
        link_area::Vector{Float64}
    end

    struct NBodyScratchWorkspace
        pos_primary_k_all::Vector{SVector{3, Float64}}
        body_force_ii::Vector{SVector{3, Float64}}   # per-body contribution, summed in body order
    end

    struct HarmonicsScratchWorkspace
        A::Matrix{Float64}       # [L+4, 3]: rolling 3-row window over the ALF triangle
        diag::Vector{Float64}    # [L+4]: position-independent diagonal A[r, r]
        R::Vector{Float64}
        I::Vector{Float64}
    end

    # ── Run-scoped env-config snapshots ─────────────────────────────────────────
    # Typed snapshots of SPACEAGORA_* environment configuration, resolved once at
    # run_simulation setup (inside any active SimulationEngineConfig override
    # scope) and stored on SharedBuffers so RHS/callback hot paths read plain
    # struct fields instead of re-parsing ENV per evaluation.  ENV access is
    # process-global in Julia, so per-call parsing serializes concurrent
    # in-process ensemble members.  Env-override semantics: values are captured
    # at run start; changing ENV mid-run has no effect on an active run.
    # The structs are pure data; the builders live with the env parsers
    # (ParallelPolicy, SimulationCallbacks, SimulationEngine).

    # Feeds ParallelPolicy.thread_policy_decision and budget-dependent routing.
    #
    # The policy knobs below are snapshotted once per run rather than read
    # from ENV on every decision: each read allocates, the decision path fires
    # once per RHS call, and the values cannot change inside a run.
    # Supertype for ParallelPolicy.PolicyContext, declared here so SharedBuffers
    # can carry the run's context with a concrete field type (see
    # SharedBuffers.policy_context). Only ParallelPolicy subtypes it.
    abstract type AbstractPolicyContext end

    struct PolicyDecisionEnvConfig
        inner_thread_budget::Int
        outer_parallel_active::Bool
        auto_min_budget_default::Int
        auto_min_budget_density::Int
        auto_min_budget_density_lockfree::Int
        auto_min_budget_thermal::Int
        adaptive_enabled::Bool
        # SPACEAGORA_PARALLEL_POLICY_V2: the revised nested-inner gate, set by
        # R7.
        policy_v2::Bool
    end

    # GRAM along-track density cache tolerances (built by
    # SimulationCallbacks._gram_track_cache_config from SPACEAGORA_GRAM_* vars).
    struct GramTrackCacheConfig
        mode::Symbol
        entry_horizon_s::Float64
        entry_alt_tol_m::Float64
        entry_ang_tol_rad::Float64
        entry_points::Int
        orbit_horizon_s::Float64
        orbit_alt_tol_m::Float64
        orbit_ang_tol_rad::Float64
        orbit_points::Int
        transition_band_m::Float64
    end

    # Per-invocation knobs consulted by density/control/thermal callbacks and
    # RHS-side atmosphere sampling.
    struct CallbackEnvConfig
        gram_track_cache::GramTrackCacheConfig
        gram_runtime_stats_enabled::Bool
        gram_track_cache_ignore_time_window::Bool
        gram_track_cache_target_use_j2::Bool
        # When true, sample_buffered_atmosphere reuses the density/temperature/wind
        # sampled once per accepted step (by the density DiscreteCallback) for every
        # RHS stage evaluation within that step, instead of requiring an exact time
        # match. Real (non-cached) GRAM density includes small-scale perturbation
        # noise that is not smooth in time; resampling it at every RK stage makes an
        # adaptive solver's step-size controller see that noise as stiffness and
        # collapse dt (measured: 2 sats / 1s mission -> 2.4M steps, 604s wall time).
        # Freezing density for the whole step removes that noise from the local
        # truncation-error estimate; altitude (the dominant driver of the smooth mean
        # density) changes negligibly over one integration step for a LEO orbit, so
        # this is a small, standard approximation -- the same idea the vacuum-predicted
        # cache already uses at a coarser (look-ahead-window) grain.
        density_freeze_per_step::Bool
        vacuum_gram_cache_enabled::Bool
        vacuum_gram_cache_npoints::Int
        vacuum_gram_cache_horizon_s::Float64
        vacuum_gram_cache_deviation_m::Float64
        density_parallel_mode::Symbol
        density_thread_threshold::Int
        density_allow_with_outer::Bool
        density_assume_threadsafe::Bool
        density_batch_mode::Symbol
        density_batch_threshold::Int
        gram_isolated_pool_mode::Symbol
        control_parallel_mode::Symbol
        control_thread_threshold::Int
        control_allow_with_outer::Bool
        control_assume_threadsafe::Bool
        thermal_parallel_mode::Symbol
        thermal_thread_threshold::Int
        thermal_allow_with_outer::Bool
        # True when the run's density model returns values that depend on the
        # order of earlier queries on the same instance (native GRAM with
        # perturbed winds; see EnvironmentModels.density_model_history_dependent).
        # The density callback then evaluates its satellites serially in index
        # order. Native GRAM freezes by default (so does an explicit
        # SPACEAGORA_DENSITY_FREEZE_PER_STEP=auto for this case), which makes
        # the dynamics' native queries the ordered once-per-step ones. Only
        # with freezing off (`0`) does per-stage sampling remain and native
        # query order may depend on thread scheduling. The control
        # callback has no such guard: a control model that queries the density
        # model itself (E-EDG) stays ordered because it is not declared
        # thread-safe, and SPACEAGORA_CONTROL_ASSUME_THREADSAFE would lift
        # that. False in a snapshot taken without a run (no model to inspect).
        density_history_dependent::Bool
    end

    # Knobs consulted by the per-RHS-call execution-plan routing chain in
    # SimulationEngine (setup.jl / dynamics_rhs.jl).
    struct RhsPlanEnvConfig
        execution_mode::Symbol
        final_assembly_direct_layout::Bool
        batch_parallel_mode::Symbol
        batch_thread_threshold::Int
        effector_parallel_mode::Symbol
        effector_thread_threshold::Int
        effector_max_threads::Int
        effector_allow_with_outer::Bool
        effector_heavy_only::Bool
        effector_cost_ns_per_item_default::Float64
        effector_cost_min_samples::Int
        effector_cost_ema_alpha::Float64
        effector_work_ns_per_worker_threshold::Float64
        effector_outer_work_scale::Float64
        flat_min_sats::Int
        flat_min_effectors::Int
        flat_work_ns_threshold::Float64
        flat_work_per_worker_ns_threshold::Float64
        flat_cost_heterogeneity_threshold::Float64
        flat_min_thread_budget::Int
        harmonics_batch_enabled::Bool
        harmonics_batch_min_sats_per_worker::Int
        # Routing only: satellites per worker before the default plan opens a
        # flat worker team (setup.jl, _rhs_harmonics_flat_min_sats_per_worker).
        harmonics_flat_min_sats_per_worker::Int
        # :on, :off or :auto (SPACEAGORA_HARMONICS_BATCH_SPIN_BARRIER); resolve
        # per call with SimulationEngine._spin_barrier_active.
        harmonics_batch_spin_barrier::Symbol
        harmonics_batch_allow_with_outer::Bool
        rhs_effector_cost_min_samples::Int
        flat_packet_target_min_ns::Float64
        flat_packet_scheduler_mode::Symbol
        flat_packet_min_items::Int
        flat_packet_work_ns_threshold::Float64
        flat_packet_heterogeneity_threshold::Float64
        flat_packet_overhead_disable_ratio::Float64
        flat_packet_overhead_min_samples::Int
        # SPACEAGORA_RHS_PLAN_STEP_CACHE, snapshotted so the per-call plan lookup does not parse ENV.
        plan_step_cache::Bool
    end

    # Concrete shape of the per-RHS-call execution plan returned by
    # SimulationEngine._rhs_execution_plan and stored in rhs_plan_override by the
    # calibration sweep.  isbits, so plans are stack-allocated in the RHS.
    const RhsEffectorDecision = @NamedTuple{use_threads::Bool, allotment::Int64, mode::Symbol, policy_applied::Bool}
    const RhsExecutionPlan = @NamedTuple{
        mode::Symbol,
        allotment::Int64,
        scheduler::Symbol,
        dominant_axis::Symbol,
        policy_applied::Bool,
        effector_decision::RhsEffectorDecision,
    }

    const _PerSatDensityModel = Union{GRAMAtmosphereModel, GRAMAtmosphereModelSurrogate}
    const _HarmonicsWorkspaceMap = Dict{UInt, HarmonicsScratchWorkspace}

    @inline function _typed_nothing_vector(::Type{T}, n::Int) where {T}
        out = Vector{Union{Nothing, T}}(undef, n)
        fill!(out, nothing)
        return out
    end

    # Width chosen for one parallel region of the RHS (see _rhs_region in
    # dynamics_rhs.jl): the widths tried so far, the fastest, how many calls
    # have run since the last search, and the width the latest call ran at.
    mutable struct RhsRegionTuner
        allotment::Int
        width::Int
        best_width::Int
        best_ns::Float64
        full_ns::Float64
        samples::Vector{Int64}
        searching::Bool
        calls::Int
        last_width::Int
    end
    RhsRegionTuner(allotment::Int) = RhsRegionTuner(allotment, allotment, allotment, Inf, Inf, Int64[], true, 0, allotment)

    # Spin-barrier choice under SPACEAGORA_HARMONICS_BATCH_SPIN_BARRIER=auto (see
    # _spin_barrier_observe! in dynamics_rhs.jl): the arm the next RHS call runs,
    # the settled choice, and the probe that compares the two in place.
    mutable struct SpinBarrierTuner
        enabled::Bool        # auto mode and more than one thread, set per solve
        on::Bool             # arm of the current call
        incumbent::Bool      # settled choice
        probing::Bool
        phase::Int           # 1: timing the incumbent, 2: timing the challenger
        skip::Int            # calls to discard after an arm switch
        samples::Vector{Int64}
        incumbent_ns::Float64
        calls::Int
        period::Int          # calls between probes; doubles while the choice holds
        probes::Int
        switches::Int
        last_start::UInt64   # time_ns() at the previous RHS call; 0 before the first
    end
    SpinBarrierTuner() = SpinBarrierTuner(false, false, false, true, 1, 1, Int64[], Inf, 0, 0, 0, 0, UInt64(0))

    # One periodic GNC clock of a run (SimulationCallbacks._run_clock_periodic_callback):
    # its callback's key, its period, and its grid origin and next tick index.
    const PeriodicClockEntry = NamedTuple{(:key, :period_s, :origin, :index),
        Tuple{Symbol, Float64, Base.RefValue{Float64}, Base.RefValue{Int}}}

    # The spacecraft one guidance, navigation or control model acts on during a
    # run, taken when the run starts, once the run-start initializers ran
    # (SimulationEngine._gnc_run_scopes):
    # - `owner`: the model, as messages name it ("control model 3 (MyController)");
    # - `declared`: its scope as declared then, a SpacecraftSelection as its own
    #   copy, so a selection changed in place later no longer equals it;
    # - `positions`: the run positions it acts on, in ascending order: every
    #   position, the BoundSpacecraft indices within the run, the CoupledSpacecraft
    #   primary, or a SpacecraftSelection's resolved positions.
    struct GNCScopeSlot
        owner::String
        declared::Any
        positions::Vector{Int}
    end

    # The run's GNC scopes, one slot per model of each group in configuration
    # order (the configuration's models, then each spacecraft's bound copies), and,
    # for the control and guidance models, the models whose scope names each
    # spacecraft: `members[i]` holds their positions in the group's tuple, in
    # configuration order. Without such lists (`nothing`) every model of the group
    # acts on every spacecraft. A checkpoint records the same scopes as its
    # `gnc_scopes` entry.
    struct GNCRunScopes
        navigation::Vector{GNCScopeSlot}
        guidance::Vector{GNCScopeSlot}
        control::Vector{GNCScopeSlot}
        guidance_members::Union{Nothing, Vector{Vector{Int}}}
        control_members::Union{Nothing, Vector{Vector{Int}}}
    end

    # A struct to hold the data shared between the callback and the integrator.
    # n_sats is a plain runtime field (not a type parameter): none of these
    # buffers are StaticArrays sized by it, so making it part of the type
    # bought no runtime performance and instead forced a fresh JIT
    # specialization of the whole RHS/effector call graph per distinct
    # satellite count -- ruinous for constellation-size sweeps (see
    # benchmarks/studies/gram_mars_fix_and_constellation_scaling).
    @kwdef struct SharedBuffers
        n_sats::Int
        densities::Vector{Float64} = zeros(Float64, n_sats)
        temperatures::Vector{Float64} = ones(Float64, n_sats)
        winds::Vector{SVector{3,Float64}} = [SVector{3,Float64}(0.0, 0.0, 0.0) for _ in 1:n_sats]
        density_sample_t::Vector{Float64} = fill(NaN, n_sats)
        density_batch_altitudes::Vector{Float64} = zeros(Float64, n_sats)
        density_batch_latitudes::Vector{Float64} = zeros(Float64, n_sats)
        density_batch_longitudes::Vector{Float64} = zeros(Float64, n_sats)
        heat_rates::Vector{Vector{Float64}} = [Float64[] for _ in 1:n_sats]
        density_models::Vector{_PerSatDensityModel} = _PerSatDensityModel[]
        gram_density_cache::Vector{Union{Nothing, GramTrackCache}} = _typed_nothing_vector(GramTrackCache, n_sats)
        vacuum_gram_caches::Vector{Union{Nothing, VacuumPredictedGRAMCache}} = _typed_nothing_vector(VacuumPredictedGRAMCache, n_sats)
        density_memos::Vector{Union{Nothing, DensityQueryMemo}} = _typed_nothing_vector(DensityQueryMemo, n_sats)
        gram_density_perturbation::Base.RefValue{Union{Nothing, GramDensityPerturbationState}} = Ref{Union{Nothing, GramDensityPerturbationState}}(nothing)
        gram_isolated_pool_models::Vector{GRAMAtmosphereModel} = GRAMAtmosphereModel[]
        gram_isolated_pool_locks::Vector{ReentrantLock} = ReentrantLock[]
        # One `ParallelPolicy.TimedChoice{Symbol}` per power-of-two bucket of native
        # items (see `_gram_auto_route_trial`). Typed `Any` because ParallelPolicy
        # is defined after this file.
        gram_route_trials::Dict{Int, Any} = Dict{Int, Any}()
        # Batches the density callback has run, for projecting the run's remaining
        # GRAM time (see `_gram_process_consider!`).
        gram_batches_seen::Base.RefValue{Int} = Ref(0)
        # Seconds the isolated pool's clones took to build (`NaN` before it exists).
        gram_pool_build_s::Base.RefValue{Float64} = Ref(NaN)
        # Fastest serial GRAM batch seen while the trial ran serial: the most the
        # pool could save per step, so the bound for building it at all.
        gram_serial_batch_s::Base.RefValue{Float64} = Ref(Inf)
        # The route being timed and when its callback entry began (`nothing`, or
        # `(trial, route, started_ns)`); the next entry closes the step sample.
        gram_step_pending::Base.RefValue{Any} = Ref{Any}(nothing)
        harmonics_workspaces::Vector{Union{Nothing, _HarmonicsWorkspaceMap}} = _typed_nothing_vector(_HarmonicsWorkspaceMap, n_sats)
        # Force and torque accumulators of spacecraft i at 2i-1 and 2i. They are
        # passed to non-inlined callees, so a fresh MVector per RHS call escapes
        # to the heap: four allocations per spacecraft per RHS call. Each
        # spacecraft is assembled by one worker per call, as for the workspaces
        # above, so a slot per spacecraft is never shared.
        rhs_force_scratch::Vector{MVector{3, Float64}} = [zero(MVector{3, Float64}) for _ in 1:(2 * n_sats)]
        nbody_workspaces::Vector{Union{Nothing, NBodyScratchWorkspace}} = _typed_nothing_vector(NBodyScratchWorkspace, n_sats)
        aero_workspaces::Vector{Union{Nothing, AeroScratchWorkspace}} = _typed_nothing_vector(AeroScratchWorkspace, n_sats)
        nbody_ephemeris_cache::Base.RefValue{Union{Nothing, NBodyEphemerisCache}} = Ref{Union{Nothing, NBodyEphemerisCache}}(nothing)
        srp_sun_ephemeris_cache::Base.RefValue{Union{Nothing, SRPSunEphemerisCache}} = Ref{Union{Nothing, SRPSunEphemerisCache}}(nothing)
        planet_frame_ephemeris_cache::Base.RefValue{Union{Nothing, PlanetFrameEphemerisCache}} = Ref{Union{Nothing, PlanetFrameEphemerisCache}}(nothing)
        harmonics_lpi_lock::ReentrantLock = ReentrantLock()
        harmonics_lpi_key::Base.RefValue{Any} = Ref{Any}(nothing)
        harmonics_lpi::Base.RefValue{SMatrix{3,3,Float64,9}} = Ref(SMatrix{3,3,Float64,9}((1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0)))
        maneuver_commands::Vector{PropulsiveManeuverCommand} = [PropulsiveManeuverCommand() for _ in 1:n_sats]
        maneuver_burn_plans::Vector{PropulsiveBurnPlan} = [PropulsiveBurnPlan() for _ in 1:n_sats]
        entry_counter::Vector{Int64} = zeros(Int64, n_sats)
        spice_runtime_counters::SpiceRuntimeCounters = SpiceRuntimeCounters()
        spice_rhs_memo_enabled::Base.RefValue{Bool} = Ref(true)
        spice_rhs_memo::SpiceRhsMemo = SpiceRhsMemo()
        current_time::Base.RefValue{Float64} = Ref(0.0)
        et_start::Base.RefValue{Float64} = Ref(0.0)
        solve_segment_end_time::Base.RefValue{Float64} = Ref(NaN)
        # Tick grid origin and end of a checkpointed or resumed run for the
        # periodic GNC callbacks (SimulationCallbacks._run_clock_periodic_callback);
        # NaN leaves each solve its own grid.
        periodic_clock_origin_s::Base.RefValue{Float64} = Ref(NaN)
        periodic_clock_horizon_s::Base.RefValue{Float64} = Ref(NaN)
        # The run's periodic clocks, in the order they first initialize (the
        # order of their callbacks), so a checkpoint can record which of them had
        # not taken the tick due at its time.
        periodic_clocks::Vector{PeriodicClockEntry} = PeriodicClockEntry[]
        # The run's GNC scopes, set when the run starts (`nothing` before).
        gnc_scopes::Base.RefValue{Union{Nothing, GNCRunScopes}} = Ref{Union{Nothing, GNCRunScopes}}(nothing)
        # A resumed run's start when ticks due there are pending, and which: the
        # clocks its checkpoint lists, as (position, period) pairs, or, for a
        # checkpoint written before that list, every clock's tick at that start
        # (up to `_same_run_time`) from the earliest pending tick time on.
        periodic_clock_pending_s::Base.RefValue{Float64} = Ref(NaN)
        periodic_clock_pending_from_s::Base.RefValue{Float64} = Ref(-Inf)
        periodic_clock_pending_clocks::Base.RefValue{Union{Nothing, Vector{Tuple{Int, Float64}}}} =
            Ref{Union{Nothing, Vector{Tuple{Int, Float64}}}}(nothing)
        debug_control::Base.RefValue{Bool} = Ref(false)
        debug_initial_derivative::Base.RefValue{Bool} = Ref(false)
        effector_cost_ns_per_item::Base.RefValue{Float64} = Ref(NaN)
        effector_cost_samples::Base.RefValue{Int64} = Ref(Int64(0))
        rhs_effector_cost_ns::Base.RefValue{Vector{Float64}} = Ref(Float64[])
        rhs_effector_cost_samples::Base.RefValue{Vector{Int64}} = Ref(Int64[])
        rhs_flat_effector_partials::Base.RefValue{Array{Float64, 3}} = Ref(Array{Float64, 3}(undef, 0, 0, 0))
        rhs_flat_effector_totals::Base.RefValue{Matrix{Float64}} = Ref(Matrix{Float64}(undef, 0, 0))
        rhs_flat_state_samples::Base.RefValue{Vector{Union{Nothing, StateSample}}} = Ref(Vector{Union{Nothing, StateSample}}())
        rhs_flat_state_pos_ii::Base.RefValue{Vector{SVector{3, Float64}}} = Ref(SVector{3, Float64}[])
        rhs_flat_state_vel_ii::Base.RefValue{Vector{SVector{3, Float64}}} = Ref(SVector{3, Float64}[])
        rhs_flat_state_mass_kg::Base.RefValue{Vector{Float64}} = Ref(Float64[])
        rhs_flat_state_q_ib::Base.RefValue{Vector{SVector{4, Float64}}} = Ref(SVector{4, Float64}[])
        rhs_flat_state_omega_body::Base.RefValue{Vector{SVector{3, Float64}}} = Ref(SVector{3, Float64}[])
        rhs_flat_planet_lpi::Base.RefValue{SMatrix{3, 3, Float64, 9}} = Ref(SMatrix{3,3,Float64,9}((1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0)))
        rhs_flat_planet_pos_pp::Base.RefValue{Vector{SVector{3, Float64}}} = Ref(SVector{3, Float64}[])
        rhs_flat_planet_vel_pp::Base.RefValue{Vector{SVector{3, Float64}}} = Ref(SVector{3, Float64}[])
        rhs_flat_planet_alt_m::Base.RefValue{Vector{Float64}} = Ref(Float64[])
        rhs_flat_planet_lat_rad::Base.RefValue{Vector{Float64}} = Ref(Float64[])
        rhs_flat_planet_lon_rad::Base.RefValue{Vector{Float64}} = Ref(Float64[])
        rhs_flat_solar_pos_ii::Base.RefValue{SVector{3, Float64}} = Ref(SVector{3, Float64}(0.0, 0.0, 0.0))
        rhs_flat_solar_t::Base.RefValue{Float64} = Ref(NaN)
        rhs_flat_work_items::Base.RefValue{Vector{Int}} = Ref(Int[])
        rhs_flat_packet_starts::Base.RefValue{Vector{Int}} = Ref(Int[])
        rhs_flat_packet_ends::Base.RefValue{Vector{Int}} = Ref(Int[])
        rhs_flat_packet_costs::Base.RefValue{Vector{Float64}} = Ref(Float64[])
        rhs_flat_packet_elapsed_ns::Base.RefValue{Vector{Int64}} = Ref(Int64[])
        rhs_flat_packet_overhead_ema::Base.RefValue{Float64} = Ref(NaN)
        rhs_flat_packet_overhead_samples::Base.RefValue{Int64} = Ref(Int64(0))
        rhs_flat_packet_disabled::Base.RefValue{Bool} = Ref(false)
        rhs_final_assembly_direct_layout_status::Base.RefValue{Int8} = Ref(Int8(0))
        rhs_final_assembly_direct_layout_stride::Base.RefValue{Int} = Ref(0)
        rhs_final_assembly_direct_layout_signature::Base.RefValue{Union{Nothing, Tuple{DataType, DataType, Int, Int}}} =
            Ref{Union{Nothing, Tuple{DataType, DataType, Int, Int}}}(nothing)
        rhs_planet_frame_prefilled::Base.RefValue{Bool} = Ref(false)
        rhs_atmosphere_prefilled::Base.RefValue{Bool} = Ref(false)
        rhs_solar_prefilled::Base.RefValue{Bool} = Ref(false)
        rhs_harmonics_batch_pool::Base.RefValue{Any} = Ref{Any}(nothing)
        # Per-region width search, on only under the adaptive policy and only
        # once the pre-solve calibration is done (execution.jl).
        rhs_region_tuning::Base.RefValue{Bool} = Ref(false)
        rhs_region_tuners::Dict{Symbol, RhsRegionTuner} = Dict{Symbol, RhsRegionTuner}()
        spin_barrier_tuner::SpinBarrierTuner = SpinBarrierTuner()
        # Per-satellite atmosphere presence flag, maintained by get_drag_state_callback.
        # The timestamp is NaN until the callback has staged a value for a known
        # integrator time, so RHS code can distinguish current state from defaults.
        in_atmosphere::Vector{Bool} = fill(false, n_sats)
        in_atmosphere_sample_t::Vector{Float64} = fill(NaN, n_sats)
        # Pre-solve calibration override: when non-nothing, _rhs_execution_plan returns
        # this plan directly, bypassing all heuristic routing logic.  Set by the
        # auto-calibration sweep in rhs_calibration.jl and cleared after the solve.
        # Concretely typed (RhsExecutionPlan): a Ref{Any} here made the plan infer
        # as Any in the RHS, boxing every plan access and re-boxing ODEParams
        # (~1.6 KB inline) on each dynamics call — ~2/3 of solve-path allocations.
        rhs_plan_override::Base.RefValue{Union{Nothing, RhsExecutionPlan}} = Ref{Union{Nothing, RhsExecutionPlan}}(nothing)
        # In-run width identification state, or `nothing` when it is off (the
        # default). Typed `Any` because the trial lives in ParallelCost, which is
        # included after this file; the RHS reads it behind a `=== nothing`
        # branch and never touches it on the hot path once identification has
        # finished, so the boxing costs one pointer comparison per call.
        #
        # Distinct from rhs_plan_override in what it is for: the override is a
        # decision already made, this is the process of making one. The trial
        # writes its answer INTO the override and then clears itself, so the
        # steady state after identification is exactly the state a pre-solve
        # sweep would have produced.
        rhs_width_trial::Base.RefValue{Any} = Ref{Any}(nothing)
        # Widest inner split the native lock admits for this solve, or
        # `typemax(Int)` for "no constraint observed".
        #
        # A plain Int, computed once per solve, because the alternative is
        # asking RuntimeServices for occupancy on the hot path -- and that
        # answer is behind the very lock whose contention is being measured, so
        # reading it per call would add an acquisition per RHS evaluation to
        # avoid acquisitions. Written after calibration, which performs enough
        # real RHS evaluations to be a representative window.
        rhs_width_ceiling::Base.RefValue{Int} = Ref{Int}(typemax(Int))
        # Whether the adaptation gate fired for this run: the workload has a
        # concretely-typed single-effector tuple, so there is nothing to adapt.
        # Set once at setup; read by the calibration sweep, which must not spend
        # ~110 discarded RHS evaluations ranking plans that cannot differ.
        adaptation_gated::Base.RefValue{Bool} = Ref{Bool}(false)
        # Per-accepted-step cache of _rhs_execution_plan's routing decision, active
        # only when SPACEAGORA_RHS_PLAN_STEP_CACHE=on (_rhs_plan_step_cache_enabled,
        # setup.jl). N_sats/thread policy don't change mid-step, so re-deriving the
        # plan (active-satellite count, effector cost decision, routing heuristics)
        # on every solver STAGE call is pure waste when a solve takes several stages
        # per accepted step. Invalidated (set to `nothing`) once per accepted step by
        # update_planet_frame_callback's affect! (planet_frame.jl), which -- like this
        # cache -- already runs exactly once per accepted step via a DiscreteCallback
        # with an always-true condition (OrdinaryDiffEq only invokes DiscreteCallback
        # affect! on accepted steps, never per stage, never on rejected steps).
        # Distinct from rhs_plan_override above: that one is a permanent, solve-wide
        # pin from calibration; this one is refreshed every accepted step.
        rhs_plan_step_cache::Base.RefValue{Union{Nothing, RhsExecutionPlan}} = Ref{Union{Nothing, RhsExecutionPlan}}(nothing)
        # Run-scoped env-config snapshots (see struct docs above).  `nothing`
        # until _initialize_runtime_env_config! runs at run_simulation setup;
        # hot-path accessors fall back to live ENV parsing when unset so
        # hand-constructed ODEParams (unit tests, withenv probes) keep the
        # read-ENV-at-use behavior.
        # Lazily-computed "any effector carries a robot-arm plan" flag.
        # _apply_coupled_robot_arm_rhs! runs for every satellite on every RHS
        # evaluation, and scanning the control + dynamic effector tuples per
        # satellite is pure waste in the (overwhelmingly common) no-robot-arm
        # case. Effector tuples are fixed for a run, so no invalidation needed.
        robot_arm_present::Base.RefValue{Union{Nothing, Bool}} = Ref{Union{Nothing, Bool}}(nothing)
        # Articulated spacecraft (any non-fixed `Joint`): per-satellite tree + Float64 workspace,
        # built once per run by `_initialize_articulated_runtimes!` (`nothing` for rigid
        # spacecraft). `articulated_present` is the run-constant flag the RHS tests first, so a
        # run without articulated spacecraft pays one Bool load per RHS call. Each satellite's
        # workspace is only touched while that satellite is being evaluated, i.e. by one thread
        # at a time (the `@batch` and serial loops partition by satellite).
        articulated_runtimes::Vector{Union{Nothing, ArticulatedRuntime}} = _typed_nothing_vector(ArticulatedRuntime, n_sats)
        articulated_present::Base.RefValue{Bool} = Ref(false)
        # `SimulationSettings.articulated_live_pose_loads` for runs with articulated spacecraft, read once at
        # setup (`_initialize_articulated_runtimes!`); one Bool load per articulated RHS call.
        articulated_live_loads::Base.RefValue{Bool} = Ref(false)
        # Compliant attachments (compliant meshes, flexible appendages mounted on links): per-satellite
        # runtime built once per run by `_initialize_attachment_runtimes!` (`nothing` for spacecraft
        # without attachments). `attachments_present` is the run-constant flag the RHS tests first
        # (one Bool load per RHS call without attachments). A satellite's runtime buffers are touched
        # by one thread at a time, like the articulated workspaces.
        attachment_runtimes::Vector{Union{Nothing, AttachmentRuntime}} = _typed_nothing_vector(AttachmentRuntime, n_sats)
        attachments_present::Base.RefValue{Bool} = Ref(false)
        contact_runtime::Base.RefValue{Union{Nothing,ContactRunState}} = Ref{Union{Nothing,ContactRunState}}(nothing)
        # Externally propagated spacecraft (shadow entries; see SimulationModel.ExternalPropagation): the run's
        # runtimes (one per propagator, built by `_initialize_external_runtimes!`), and for each satellite the
        # runtime index (0 = ordinary) and its position among that propagator's owned spacecraft.
        # `external_present` is the run-constant flag the RHS tests first.
        external_runtimes::Vector{Any} = Any[]
        external_owner::Vector{Int} = zeros(Int, n_sats)
        external_local::Vector{Int} = zeros(Int, n_sats)
        external_present::Base.RefValue{Bool} = Ref(false)
        policy_env_config::Base.RefValue{Union{Nothing, PolicyDecisionEnvConfig}} = Ref{Union{Nothing, PolicyDecisionEnvConfig}}(nothing)
        # The run's scoped ParallelPolicy.PolicyContext, captured at setup in the
        # task that owns the solve (SPACEAGORA_PARALLEL_POLICY_V2 only; `nothing`
        # otherwise). Typed through AbstractPolicyContext because ConfigTypes is
        # assembled before ParallelPolicy exists; a concrete union keeps the
        # observation call's keyword tuple statically typed, where an `Any` here
        # would cost a dynamic dispatch per satellite per RHS call.
        #
        # Why it must travel in the buffers: `with_policy_context` scopes the
        # context through task-local storage, and task-local storage is NOT
        # inherited by spawned tasks. The per-satellite effector observation in
        # dynamics_rhs.jl runs inside Polyester `@batch` bodies, i.e. on worker
        # tasks, so without this every such observation fell through to the
        # process-global context: it took the global lock the per-context lock
        # was introduced to avoid, and it wrote its elapsed-time EMA where the
        # hint-layer gate -- reading the scoped context -- could never see it.
        policy_context::Base.RefValue{Union{Nothing, AbstractPolicyContext}} =
            Ref{Union{Nothing, AbstractPolicyContext}}(nothing)
        # Pre-solve calibrated width for the density callback (V2 only; see
        # _calibrate_density_callback_width! in rhs_calibration.jl). 0 means no
        # override: the per-call decision runs as usual. A positive value is
        # returned by _density_callback_thread_decision without consulting the
        # policy, with policy_applied=false since nothing was decided per call.
        density_callback_width::Base.RefValue{Int} = Ref{Int}(0)
        rhs_env_config::Base.RefValue{Union{Nothing, RhsPlanEnvConfig}} = Ref{Union{Nothing, RhsPlanEnvConfig}}(nothing)
        callback_env_config::Base.RefValue{Union{Nothing, CallbackEnvConfig}} = Ref{Union{Nothing, CallbackEnvConfig}}(nothing)
        # Set when a resumed run restored the callbacks' run state from its
        # checkpoint (`_restore_callback_checkpoint_state!`): the callbacks then
        # skip their run-start resets.
        callback_resume::Base.RefValue{Bool} = Ref(false)
        # Set when a resumed run will put back the models' own run state from its
        # checkpoint after the run-start initializers (`_restore_model_checkpoint_state!`):
        # an initializer may skip work the restore replaces.
        model_resume::Base.RefValue{Bool} = Ref(false)
    end

    # SaveData is an output/persistence boundary and intentionally remains heterogeneous.
    const SaveData = Dict{Symbol, Any}
    @kwdef struct SaveCache
        # Define fields to store cached data for saving results during the simulation for expensive computations, e.g., drag, lift, density, etc.
        # Vector stores the values for each satellite if simulating multiple satellites in parallel, at a given time step, then passes to the SaveData struct at the end of the time step for saving results
        ρ_cache::Vector{Float64} = []
        heat_rate_cache::Vector{Float64} = []
        drag_cache::Vector{SVector{3,Float64}} = []
        lift_cache::Vector{SVector{3,Float64}} = []
        cross_cache::Vector{SVector{3,Float64}} = []
        # Initial savers run before the solver initializes its RHS. These
        # destinations are populated once from the first unperturbed RHS at
        # the initial time, never from a pre-solve calibration probe.
        initial_force_output_pending::Base.RefValue{Bool} = Ref(false)
        initial_force_output_time::Base.RefValue{Float64} = Ref(NaN)
        initial_force_output_state::Base.RefValue{Any} = Ref{Any}(nothing)
        initial_force_output_destinations::Vector{Tuple{Symbol, Any}} = Tuple{Symbol, Any}[]
        # Add more fields as needed to store the relevant data for saving results
    end

    
    # n_sats is a plain runtime field, not a type parameter -- see the
    # SharedBuffers docs above for why. `A` remains a genuine type parameter:
    # it varies by density-model/config type, a legitimate multiple-dispatch
    # axis (unlike n_sats, nothing dispatches on a *specific* n_sats value).
    #
    # Deliberately NOT @kwdef: with only one type parameter left, a @kwdef
    # auto-generated keyword constructor (`ODEParams{A}(; ...) where A`, zero
    # positional args, A free) has the exact same callable signature as a
    # hand-written outer constructor that also leaves A free to be inferred
    # from `args` -- Julia treats those as the same method and silently
    # overwrites one, which is a hard error under module precompilation. So
    # this struct declares plain fields (no inline defaults) and gets its
    # positional inner constructor from Julia's normal default; the keyword
    # constructor below (with defaults/validation) is the only public API and
    # has a genuinely different signature (0 positional args vs. 6), so the
    # two coexist without conflict.
    #
    # Mutable with every field `const`, so it lives on the heap and is passed
    # by reference. As an immutable it was stored inline, about 2.4 KB with the
    # whole SimulationConfiguration, and every runtime-dispatched call or
    # closure that took `p` copied it to the heap: once per spacecraft per RHS
    # evaluation at the control-effector barrier, about 40% of a coupled solve's
    # allocation. `const` keeps the fields as fixed as before, so the compiler
    # may still hoist their loads.
    mutable struct ODEParams{A <: SimulationConfiguration}
        # m::Model = Model()                      # Model struct
        # cnf::Cnf = Cnf()            # Configuration parameters
        # solution::Solution = Solution() # Solution struct
        # index_phase_aerobraking::Float64 = 0.0  # Phase index for aerobraking control
        # ip::InitialParameters                     # Input parameters struct
        # aerobraking_phase::Int64 = 0          # Aerobraking phase
        # t_prev::Float64 = 0.0                 # Previous time for Gram calls
        # date_initial::Any          # Initial date time
        # time_0::Float64 = 0.0                  # Initial time
        # initial_state::Initial_condition         # Initial state struct
        # gram_atmosphere::Any = nothing   # GRAM atmosphere data
        # gram::Any = nothing              # GRAM object
        # numberofpassage::Int64 = 0       # Current passage number
        # orientation_sim::Bool = false    # Flag for orientation simulation
        const n_sats::Int
        const args::A # Arguments dictionary
        const shared_buffers::SharedBuffers # Shared buffers for callback and integrator
        const is_active::Vector{Bool} # Vector to track which satellites are still active in the simulation
        const orbit_counter::Vector{Int64} # Counter for the number of orbits completed
        const save_cache::SaveCache # Cache for saving results
    end

    function ODEParams(;
        n_sats::Int,
        args=SimulationConfiguration(),
        shared_buffers=SharedBuffers(n_sats=n_sats),
        is_active::Vector{Bool}=[true for _ in 1:n_sats],
        orbit_counter::Vector{Int64}=ones(Int64, n_sats),
        save_cache::SaveCache=SaveCache(),
    )
        args isa SimulationConfiguration || throw(ArgumentError("ODEParams args must be a SimulationConfiguration."))
        shared_buffers isa SharedBuffers || throw(ArgumentError("ODEParams shared_buffers must be a SharedBuffers."))
        return ODEParams{typeof(args)}(
            n_sats,
            args,
            shared_buffers,
            is_active,
            orbit_counter,
            save_cache,
        )
    end
    # solution = Solution()

    # function reset_config()
    #     global model = Model()
    #     global cnf = Cnf()
    #     global controller = Controller()
    #     global solution = Solution()
    # end
end
