module PerturbationEffectors
    using ...ConfigTypes: ODEParams, NBodyScratchWorkspace, HarmonicsScratchWorkspace
    using ...AbstractTypes: AbstractPlanet, AbstractForceTorqueModel
    using ...EffectorSampling: StateSample, EnvironmentSample, ThirdBodyEphemerisSample, EffectorEnvironmentRequirements, LinkStateSample
    using ..DynamicEffectors: facet_wrench_sum
    import ...EffectorSampling: link_wrench_capable, link_wrench
    using ...Planets: Earth, Mars, Venus, Moon, Titan, EARTH_MU_M3S2, _third_body_gm_m3s2, _warn_gm_fallback
    using ...EphemeridesModels: spice_position_j2000_m, ephemerides_frame_lpi, ephemerides_sun_ii
    using ...ParallelPolicy
    using ....RuntimeServices: SPICE_LOCK
    using ...SimulationModel: SRPSunEphemerisCache, NBodyEphemerisCache, PlanetFrameEphemerisCache, SpiceRhsMemo
    using ...SimulationModel: ephemerides_cache_key, ephemerides_requires_spice
    using ..GravityEffectors: encke_point_mass_difference
    using ...ParallelPolicy: _multibody_thread_decision
    # Shared geodetic conversion for the IGRF field option.
    using ...FrameTransforms: rtolatlong
    using StaticArrays
    import ..DynamicEffectors: wrench, environment_requirements
    import ...EffectorSampling: gravity_backbone_structure, gravity_backbone_acceleration_ii, gravity_backbone_relative_acceleration_ii
    import ...EffectorSampling: gravity_backbone_kick_structure, gravity_backbone_kick_acceleration_ii

    export NBodyGravityModel, GravitationalHarmonicsModel, SolarRadiationPressureModel, FacetSolarRadiationPressureModel
    export srp, srp_cannonball_accel, planetary_albedo_accel, planetary_ir_accel
    export MagneticTorqueRodModel, get_magnetic_field_dipole, calculate_magnetic_torque, rod_field_body
    export EddyCurrentDampingModel, eddy_damping_torque
    export LVLHCascadeAttitudeControlModel

    # Read once at module load; avoids a syscall + string allocation on every harmonics call.
    const _DEBUG_COMPARE_J2 = Ref{Bool}(
        lowercase(strip(get(ENV, "SPACEAGORA_DEBUG_COMPARE_J2", "0"))) in ("1", "true", "yes", "on")
    )

    include(joinpath(@__DIR__, "..", "perturbations.jl"))
end
