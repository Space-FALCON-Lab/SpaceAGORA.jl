module AerodynamicEffectors
    using ...Structure
    using ...ConfigTypes: ODEParams, AeroScratchWorkspace
    using ...AbstractTypes: AbstractForceTorqueModel
    using ...EffectorSampling: StateSample, EnvironmentSample, EffectorEnvironmentRequirements, LinkStateSample
    import ...EffectorSampling: link_wrench_capable, link_wrench, link_wrench_store!
    using ...ParallelPolicy
    using ...Kinematics
    import ...SimulationModel
    using ...SimulationModel: rot
    using LinearAlgebra
    using StaticArrays
    import ..DynamicEffectors: wrench, wrench_caching!, environment_requirements, solver_partition
    using ..DynamicEffectors: facet_wrench_sum

    export AerodynamicCoefficientConstant, AerodynamicCoefficientfM, AerodynamicCoefficientNoBallisticFlight
    export AerodynamicCommandedAreaDragModel, FacetDragModel
    export MeshAeroPanels, MeshAeroSurrogate, AerodynamicCoefficientMeshSurrogate, MESH_AERO_MAX_DEGREE
    export mesh_aero_panels, panel_aero_coefficients, panel_aero_coefficients_split, panel_shadow_mask, panel_projected_area
    export fit_mesh_aero_surrogate, mesh_aero_coefficients, write_mesh_aero_surrogate, read_mesh_aero_surrogate

    using ...FrameTransforms
    include(joinpath(@__DIR__, "..", "aerodynamic_wrench_models.jl"))
    include(joinpath(@__DIR__, "..", "facet_drag.jl"))
    include(joinpath(@__DIR__, "..", "aerodynamic_mesh_surrogate.jl"))
end
