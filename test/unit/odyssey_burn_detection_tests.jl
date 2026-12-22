using Test
include(joinpath(@__DIR__, "..", "..", "scripts", "telemetry", "odyssey_burn_detection.jl"))

@testset "Odyssey kernel burn detection" begin
    t = collect(0.0:5.0:20000.0)
    velocity = repeat([0.0, 3000.0, 0.0], 1, length(t))
    # a slowly varying ~1 mm/s^2 floor, like the gravity-model error at apoapsis
    residual = zeros(3, length(t))
    residual[1, :] = 1e-3 .* (1 .+ 0.5 .* sin.(t ./ 3000))
    @test isempty(detect_burns(t, residual, velocity; threshold_mps2=1e-3))   # the floor alone, below the burn threshold only after detrending
    first_burn = findall(x -> 5000 <= x < 5015, t)   # 3 samples, 15 s
    residual[2, first_burn] .= -0.01                  # retrograde, 0.15 m/s
    residual[1, findfirst(==(12000.0), t)] = 0.5      # cross-track artifact, 2.5 m/s
    burns = detect_burns(t, residual, velocity)
    @test length(burns) == 2
    burn, artifact = burns
    @test burn.t_start == 5000.0 && burn.t_end == 5010.0
    @test burn.dv_mps ≈ 0.15 atol=0.01
    @test burn.dv_tan_mps ≈ -0.15 atol=0.01
    @test abs(artifact.dv_tan_mps) < 1e-12

    @test locate_listed_burn(burns, -0.145, 4000.0, 6000.0) == burn
    # the burn is in the next orbit's window, so the listed orbit is wrong
    @test_throws ErrorException locate_listed_burn(burns, -0.145, 6000.0, 8000.0)
    # wrong sign, wrong size, and an artifact that is not along-track all fail
    @test_throws ErrorException locate_listed_burn(burns, 0.145, 4000.0, 6000.0)
    @test_throws ErrorException locate_listed_burn(burns, -0.3, 4000.0, 6000.0)
    @test_throws ErrorException locate_listed_burn(burns, 2.5, 11000.0, 13000.0)
    err = try; locate_listed_burn(burns, -0.145, 6000.0, 8000.0); catch e; e; end
    @test occursin("0.15", sprint(showerror, err))   # the nearby burn is listed
end
