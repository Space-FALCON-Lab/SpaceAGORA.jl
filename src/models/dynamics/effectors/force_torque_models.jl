"""
    Wrapper module for all dynamic effector models (all forces/torques)
"""
module DynamicEffectors
    using ..EffectorSampling: wrench, wrench_caching!, environment_requirements, solver_partition
    using ..QuaternionMath: rot
    using LinearAlgebra, StaticArrays

    # The facet loop shared by the facet SRP and facet drag wrenches.
    include(joinpath(@__DIR__, "facet_wrench.jl"))

    include(joinpath(@__DIR__, "force_torque_models", "gravity_effectors.jl"))
    include(joinpath(@__DIR__, "force_torque_models", "aerodynamic_effectors.jl"))
    include(joinpath(@__DIR__, "force_torque_models", "perturbation_effectors.jl"))
    include(joinpath(@__DIR__, "force_torque_models", "guidance_models.jl"))
    include(joinpath(@__DIR__, "force_torque_models", "robot_arm_reaction_effector.jl"))
    include(joinpath(@__DIR__, "force_torque_models", "reaction_wheel_momentum.jl"))
    include(joinpath(@__DIR__, "force_torque_models", "laser_force_effectors.jl"))

    include(joinpath(@__DIR__, "force_torque_models", "plume_surface_interaction.jl"))

    # Gravity helpers still rely on perturbation calculations for legacy aerobraking paths.
    @eval GravityEffectors using ..PerturbationEffectors

    using .GravityEffectors: ConstantGravityModel, InverseSquaredGravityModel, InverseSquaredJ2GravityModel
    using .GravityEffectors: GravityGradientTorqueModel
    using .GravityEffectors: aerobraking_gravity_force_ii
    using .AerodynamicEffectors: AerodynamicCoefficientConstant, AerodynamicCoefficientfM, AerodynamicCoefficientNoBallisticFlight
    using .AerodynamicEffectors: AerodynamicCommandedAreaDragModel, FacetDragModel
    using .AerodynamicEffectors: _parse_bool_env, _multibody_outer_parallel_hint, collect_and_reset_link_wrenches!
    using .AerodynamicEffectors: _multibody_parallel_mode, _multibody_thread_threshold, _multibody_max_threads, refresh_multibody_parallel_mode!
    using .AerodynamicEffectors: _threadid_capacity, _multibody_use_threads, _multibody_thread_decision
    using .AerodynamicEffectors: _make_aero_scratch_workspace, _ensure_aero_workspace_capacity!, _aero_workspace_for_sat!
    using .AerodynamicEffectors: MeshAeroPanels, MeshAeroSurrogate, AerodynamicCoefficientMeshSurrogate, MESH_AERO_MAX_DEGREE
    using .AerodynamicEffectors: mesh_aero_panels, panel_aero_coefficients, panel_aero_coefficients_split, panel_shadow_mask, panel_projected_area
    using .AerodynamicEffectors: fit_mesh_aero_surrogate, mesh_aero_coefficients, write_mesh_aero_surrogate, read_mesh_aero_surrogate
    using .PerturbationEffectors: NBodyGravityModel, GravitationalHarmonicsModel, SolarRadiationPressureModel, FacetSolarRadiationPressureModel
    using .PerturbationEffectors: MagneticTorqueRodModel, get_magnetic_field_dipole, calculate_magnetic_torque, rod_field_body
    using .PerturbationEffectors: EddyCurrentDampingModel, eddy_damping_torque
    using .PerturbationEffectors: LVLHCascadeAttitudeControlModel
    using .PerturbationEffectors: srp, srp_cannonball_accel, _spice_query_name
    using .PerturbationEffectors: planetary_albedo_accel, planetary_ir_accel
    using .PerturbationEffectors: _make_nbody_scratch_workspace, _ensure_nbody_workspace_capacity!, _nbody_workspace_for_sat!
    using .PerturbationEffectors: _make_harmonics_scratch_workspace, _harmonics_workspace_for_sat!
    using .PerturbationEffectors: _nbody_body_position_from_cache_j2000_m, _srp_sun_position_from_cache_j2000_m
    using .PerturbationEffectors: eclipse_area_calc
    using .GuidanceModels: AerobrakingCampaignPropulsiveManeuverGuidanceModel
    using .RobotArmReactionEffectors: RobotArmReactionEffector
    using .ReactionWheelMomentum: WheelSpeedSpline, ReactionWheelMomentumModel, ReactionWheelMomentumState
    using .ReactionWheelMomentum: wheel_speed_spline, wheel_spline_value, wheel_spline_derivative
    using .ReactionWheelMomentum: wheel_momentum_body, wheel_momentum_rate_body, wheel_reaction_torque, wheel_speeds_rad_s
    using .LaserForceEffectors: force_on_endpoint, laser_force_on_spacecraft

    using .PlumeSurfaceInteraction: PlumeSurfaceConfig, PlumeSurfaceInteractionModel, PlumeSurfaceState, plume_surface_footprint, plume_erosion_onset_height, plume_ground_effect_force, plume_quantities
    export PlumeSurfaceConfig, PlumeSurfaceInteractionModel, PlumeSurfaceState, plume_surface_footprint, plume_erosion_onset_height, plume_ground_effect_force, plume_quantities

    export ConstantGravityModel, InverseSquaredGravityModel, InverseSquaredJ2GravityModel, GravityGradientTorqueModel
    export NBodyGravityModel, GravitationalHarmonicsModel, SolarRadiationPressureModel, FacetSolarRadiationPressureModel
    export aerobraking_gravity_force_ii, srp, srp_cannonball_accel, planetary_albedo_accel, planetary_ir_accel
    export MagneticTorqueRodModel, get_magnetic_field_dipole, calculate_magnetic_torque, rod_field_body
    export EddyCurrentDampingModel, eddy_damping_torque
    export LVLHCascadeAttitudeControlModel
    export AerodynamicCoefficientConstant, AerodynamicCoefficientfM, AerodynamicCoefficientNoBallisticFlight
    export AerodynamicCommandedAreaDragModel, FacetDragModel
    export MeshAeroPanels, MeshAeroSurrogate, AerodynamicCoefficientMeshSurrogate, MESH_AERO_MAX_DEGREE
    export mesh_aero_panels, panel_aero_coefficients, panel_aero_coefficients_split, panel_shadow_mask, panel_projected_area
    export fit_mesh_aero_surrogate, mesh_aero_coefficients, write_mesh_aero_surrogate, read_mesh_aero_surrogate
    export wrench, wrench_caching!, environment_requirements, solver_partition
    export AerobrakingCampaignPropulsiveManeuverGuidanceModel
    export RobotArmReactionEffector
    export WheelSpeedSpline, ReactionWheelMomentumModel, ReactionWheelMomentumState
    export wheel_speed_spline, wheel_spline_value, wheel_spline_derivative
    export wheel_momentum_body, wheel_momentum_rate_body, wheel_reaction_torque, wheel_speeds_rad_s
    export force_on_endpoint, laser_force_on_spacecraft, is_gravitational
    # Which effectors model gravity (after the gravity models are in scope).
    include(joinpath(@__DIR__, "force_torque_models", "gravitational.jl"))
end
