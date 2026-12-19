module ConcurrencyTraitTests
# `concurrency` is the one declaration behind the per-group thread-safety
# queries; the old names must keep answering what they answered and stay
# extendable.
using Test, SpaceAGORA
const SM = SpaceAGORA.SimulationModel
const SE = SpaceAGORA.SimulationEngine
const CB = SM.SimulationCallbacks

struct Undeclared end
struct ViaConcurrency end
struct ViaOldName end
struct ReadsDensity end
CB.concurrency(::ViaConcurrency) = CB.PerSpacecraft()
CB.control_model_threadsafe(::ViaOldName) = true
CB.concurrency(::ReadsDensity) = CB.PerSpacecraft(reads=(:density,))

# The callback parameters of a run whose density queries depend on their order, and of one whose do not.
struct OrderDependentDensity <: SM.AbstractDensityModel end
SM.EnvironmentModels.density_model_history_dependent(::OrderDependentDensity) = true
run_args(density_model, wind) = (args=(environment_model=(density_model=density_model, wind=wind),),)

@testset "concurrency declarations" begin
    thruster = SM.BaseThrusterModel(thrust=[0.5], direction=[0.0], Δv=[0.0], start_burn_time=[0.0],
        stop_burn_time=[10.0], Isp=[300.0])
    @test CB.concurrency(Undeclared()) isa CB.Serial
    @test CB.PerSpacecraft().reads == () && CB.PerSpacecraft().writes == ()

    @test CB.concurrency(thruster) isa CB.PerSpacecraft
    @test CB.concurrency(SM.NoAtmosphereModel()) isa CB.PerSpacecraft
    @test CB.concurrency(SM.ConstantDensityModel(1e-6, 220.0)) isa CB.Serial
    @test CB.concurrency(SM.InverseSquaredGravityModel()) == CB.PerSpacecraft()
    mesh_like = SM.AerodynamicCoefficientfM()
    @test CB.concurrency(mesh_like) == CB.PerSpacecraft(writes=(:aero_cache,))
    @test CB.writes_resource(mesh_like, :aero_cache)
    @test !CB.writes_resource(SM.InverseSquaredGravityModel(), :aero_cache)
end

@testset "old names answer from the declaration and stay extendable" begin
    thruster = SM.BaseThrusterModel(thrust=[0.5], direction=[0.0], Δv=[0.0], start_burn_time=[0.0],
        stop_burn_time=[10.0], Isp=[300.0])
    for (model, expected) in ((thruster, true), (Undeclared(), false), (ViaConcurrency(), true))
        @test CB.gnc_model_threadsafe(model) == expected
        @test CB.control_model_threadsafe(model) == expected
    end
    @test CB.density_model_threadsafe(SM.NoAtmosphereModel())
    @test !CB.density_model_threadsafe(SM.ConstantDensityModel(1e-6, 220.0))
    @test SE._dynamic_effector_threadsafe(SM.AerodynamicCoefficientfM())
    @test !SE._dynamic_effector_threadsafe(Undeclared())

    # Declared through the old name only: the decision still sees it.
    @test CB.control_model_threadsafe(ViaOldName())
    @test CB._may_thread(ViaOldName(), run_args(SM.NoAtmosphereModel(), false), CB.control_model_threadsafe(ViaOldName()))
end

@testset "a density reader stays serial under order-dependent density" begin
    safe = run_args(SM.NoAtmosphereModel(), true)
    ordered = run_args(OrderDependentDensity(), true)
    @test CB._may_thread(ReadsDensity(), safe, true)
    @test !CB._may_thread(ReadsDensity(), ordered, true)
    @test !CB._may_thread(ReadsDensity(), safe, false)
    # Winds off: the model's order dependence is not visible.
    @test CB._may_thread(ReadsDensity(), run_args(OrderDependentDensity(), false), true)
    @test CB._may_thread(ViaConcurrency(), ordered, true)
    @test CB._may_thread(ViaConcurrency(), nothing, true)
end

@testset "at most one aerodynamic writer per effector stack" begin
    fm = SM.AerodynamicCoefficientfM()
    grav = SM.InverseSquaredGravityModel()
    @test SE._dynamic_effectors_parallel_supported((grav, fm))
    @test !SE._dynamic_effectors_parallel_supported((fm, fm))
    @test !SE._dynamic_effectors_parallel_supported((grav, Undeclared()))
end
end
