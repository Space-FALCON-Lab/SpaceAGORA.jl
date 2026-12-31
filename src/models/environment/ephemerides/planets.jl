module Planets
    include(joinpath(@__DIR__, "..", "..", "environment", "ephemerides", "planet_shapes.jl"))
    using ..AbstractTypes: AbstractPlanet
    using StaticArrays
    using CSV
    using SPICE
    export Earth, Mars, Venus, Moon, Titan
    # The default kernel folder, resolved when called rather than baked into the compiled image.
    # A folder under the current directory wins, so a user who keeps `data/` where Julia starts
    # keeps using it; otherwise the package's own copy, so a process worker started from any
    # other folder still finds the kernels.
    function default_spice_path(relative::String="data/GRAMSuite.jl/GRAM Suite 2.0/SPICE")
        return ispath(relative) ? abspath(relative) : joinpath(pkgdir(@__MODULE__), relative)
    end
    const SPICE_LOCK = parentmodule(parentmodule(@__MODULE__)).RuntimeServices.SPICE_LOCK
    # Every lock site in this file is planet construction, kernel furnishing or a
    # body-constant lookup -- setup, not solve. They are attributed so that a
    # solve's occupancy is not silently missing the setup that preceded it, and
    # so that a run whose "lock cost" is really kernel loading reads as such.
    const _SPICE_BODY_LOCK =
        parentmodule(parentmodule(@__MODULE__)).RuntimeServices.tracked_lock(:spice_body)
    # Last-resort GMs, used only when no GM kernel matches the loaded DE (see
    # `_gm_or_fallback`). The third-body table reads EARTH_MU_M3S2 the same way.
    const MARS_MU_M3S2 = 0.4282837285418775e5 * 1e9
    # Earth GM, JPL DE430: BODY399_GM = 398600.435436096 km^3/s^2 in NAIF gm_de431.tpc
    # (DE430 and DE431 share GM values; the DE430 header header.430_572 gives the
    # same number via GMB and EMRAT).
    const EARTH_MU_M3S2 = 3.98600435436096e14

    # Planet constructors (Earth(), Mars(), ...) are called once per case setup, but
    # some callers (e.g. Monte Carlo sample loops that build a fresh mission config
    # per trial) call them many times per process. `furnsh` has no cheap "already
    # loaded" check of its own and CSPICE's kernel table is a fixed-size global
    # resource with no automatic eviction, so reloading the same kernel path
    # thousands of times in one process without ever unloading eventually exhausts
    # it ("Insufficient dynamic kernel table space" / "too many kernels loaded").
    # Track furnished paths here so repeat construction is a cheap no-op instead of
    # a repeat furnsh call.
    const _FURNISHED_KERNELS = Set{String}()
    # Ephemeris consumers must discard cached values after any managed kernel
    # change, even when their body and epoch are unchanged. For example, a
    # planetary-kernel override replaces every planet's position.
    # Reads and writes are protected by the shared SPICE lock.
    const _SPICE_KERNEL_POOL_GENERATION = Ref{UInt}(0)
    # Lunar body-fixed frame of the lunar kernels the Moon constructor furnished.
    # Written during setup under the SPICE body lock, then only read, including
    # allocation-free from the solve's frame lookups in other modules.
    const MOON_BODY_FIXED_FRAME = Ref("MOON_PA_DE421")
    const _PCK_OVERRIDE_PATHS = Ref{Union{Nothing, Vector{String}}}(nothing)
    const _PCK_APPLIED_KERNEL_COUNT = Ref(-1)

    # Two things can desynchronise this cache from CSPICE's actual pool.
    #
    # `kclear()` wipes CSPICE's own kernel pool but has no way to know about this
    # cache (or the planet-instance caches below), so anything that calls `kclear()`
    # must call this too — otherwise a kernel already in `_FURNISHED_KERNELS` gets
    # skipped on the next furnish even though `kclear()` just unloaded it from CSPICE,
    # leaving lookups (e.g. utc2et needing the leapseconds kernel) failing against an
    # empty pool. Also drops the cached Earth()/Mars()/etc. instances themselves
    # (defined further down, near their constructors) since those were built from
    # kernels that no longer exist post-kclear.
    #
    # PRECOMPILATION is the second route, and it is worse because it is silent
    # and permanent. `_FURNISHED_KERNELS` is a module-level `const`, so a
    # precompile workload that constructs a SPICE-backed planet bakes the
    # furnished paths into the pkgimage; every later process then starts with a
    # cache claiming kernels are loaded and a CSPICE pool that is empty, and
    # nothing furnishes them again. `src/precompile_workload.jl` calls this at
    # the end of `@setup_workload` for exactly that reason.
    @inline function _reset_furnished_kernels!()
        lock(_SPICE_BODY_LOCK) do
            empty!(_FURNISHED_KERNELS)
            _PCK_OVERRIDE_PATHS[] = nothing
            _PCK_APPLIED_KERNEL_COUNT[] = -1
            empty!(_EARTH_CACHE)
            empty!(_MARS_CACHE)
            empty!(_VENUS_CACHE)
            empty!(_TITAN_CACHE)
            empty!(_MOON_CACHE)
            _GM_MATCH[] = (de = "", kernel = nothing)
            _SPICE_KERNEL_POOL_GENERATION[] += UInt(1)
        end
        return nothing
    end

    @inline function _furnsh_once(kernel_path::String; force::Bool=false)
        resolved = abspath(kernel_path)
        lock(_SPICE_BODY_LOCK) do
            !force && resolved in _FURNISHED_KERNELS && return nothing
            furnsh(resolved)
            _SPICE_KERNEL_POOL_GENERATION[] += UInt(1)
            push!(_FURNISHED_KERNELS, resolved)
            return nothing
        end
        return nothing
    end
    # Kernels loaded directly (not through a meta-kernel), in load order. CSPICE
    # answers overlapping kernels by load order, so this list, not the set of
    # paths, is what fixes the ephemeris.
    function _loaded_kernel_files()::Vector{String}
        lock(_SPICE_BODY_LOCK) do
            files = String[]
            for i in 1:ktotal("ALL")
                file, _, source, _ = kdata(i, "ALL")
                isempty(source) && push!(files, file)
            end
            return files
        end
    end

    # Make this process's kernel pool exactly `files`, in order.
    function _load_kernel_files!(files::AbstractVector{<:AbstractString})::Nothing
        _loaded_kernel_files() == files && return nothing
        lock(kclear, _SPICE_BODY_LOCK)
        _reset_furnished_kernels!()
        foreach(_furnsh_once, files)
        return nothing
    end
    δ(i, j) = ==(i, j)

    @kwdef mutable struct TopographyHarmonicsWorkspace
        Clm::Matrix{Float64} = [0.0 0.0 0.0; 0.0 0.0 0.0; 0.0 0.0 0.0]
        Slm::Matrix{Float64} = [0.0 0.0 0.0; 0.0 0.0 0.0; 0.0 0.0 0.0]
        Plm::Matrix{Float64} = [0.0 0.0 0.0; 0.0 0.0 0.0; 0.0 0.0 0.0]
        fn::Vector{Float64} = [0.0, 0.0, 0.0]
        G::Matrix{Float64} = [0.0 0.0 0.0; 0.0 0.0 0.0; 0.0 0.0 0.0]
        H::Matrix{Float64} = [0.0 0.0 0.0; 0.0 0.0 0.0; 0.0 0.0 0.0]
    end # struct HarmonicsWorkspace

    @kwdef struct Earth <: AbstractPlanet
        name::String = "Earth" # Name of the planet
        Rp_e::Float64 = 6.3781366e6 # Equatorial radius in meters (SPICE pck00011)
        Rp_p::Float64 = 6.3567519e6 # Polar radius in meters (SPICE pck00011)
        Rp_m::Float64 = 6.371008366666667e6  # Mean radius in meters (SPICE pck00011)
        mass::Float64  = 5.972e24 # Mass in kg
        p::Float64 = 101325.0 # Surface pressure in Pascals
        k::Float64 = 1.83e-4 # Chapman heating coefficient, kg^0.5/m
        ω::SVector{3, Float64} = SVector{3, Float64}(0.0, 0.0, 7.2921158553e-5) # Angular velocity vector in rad/s (IAU-82 GMST mean rate, matching the SimpleEphemeridesModel Earth frame propagation)
        μ::Float64 = EARTH_MU_M3S2 # Standard gravitational parameter in m^3/s^2 (JPL DE430)
        J2::Float64 = 1.08263e-3 # J2 coefficient
        g_ref::Float64 = 9.80665 # Standard gravity in m/s^2
        ρ_ref::Float64 = 1.225 # Sea level atmospheric density in kg/m^3
        h_ref::Float64 = 0.0 # Reference altitude for exponential atmosphere in meters
        H::Float64 = 8.5e3 # Scale height for exponential atmosphere in meters
        R::Float64 = 287.1 # Specific gas constant for dry air in J/(kg*K)
        T_ref::Float64 = 288.15 # Reference temperature for exponential atmosphere in K
        γ::Float64 = 1.4 # Ratio of specific heats for air
        T::Float64 = 300.0 # Surface temperature in K
        μ_fluid::Float64 = 1.5e-5 # Dynamic viscosity of air in Pa*s
        Lz::Float64 = -9.8e-3 # Vertical temperature gradient in K/m for calculating temperature at altitude
        α::Float64 = 0.0 # Right-ascension of north pole relative to J2000 in degrees
        δ::Float64 = 0.0 # Declination of north pole relative to J2000 in degrees
        L_PI::MMatrix{3, 3, Float64} = MMatrix{3, 3, Float64}(zeros(3, 3)) # Rotation matrix from J2000 to planet-fixed frame, function of time
        topography_workspace::TopographyHarmonicsWorkspace = TopographyHarmonicsWorkspace() # Workspace for calculating topography harmonics
        polyfit_coeffs::Vector{Float64} = [-1.7539409645214832e-57, 2.735656076315809e-53, -1.8243490769488347e-49, 6.504765617793163e-46, -1.1637408657034938e-42, 8.044884138893168e-41, 4.264962263039017e-36, -7.651115834387683e-33, -3.188248308052816e-30, 3.8370830656820503e-26, -8.557502178008995e-23, 1.137879849173412e-19, -1.0408232216096158e-16, 6.834085016894604e-14, -3.2506596548183e-11, 1.1089006707870246e-08, -2.639423772958483e-06, 0.0004165844083994442, -0.03967261693733797, 1.8349343859319074, -38.14918904018883]
        topography_function::Function = Earth_elevation! # Function to calculate elevation based on topography
    end # struct Earth

    @kwdef struct Mars <: AbstractPlanet
        name::String = "Mars" # Name of the planet
        Rp_e::Float64 = 3.396190e6 # Equatorial radius in meters
        Rp_p::Float64 = 3.3762e6 # Polar radius in meters
        Rp_m::Float64 = 3.3895e6 # Mean radius in meters
        mass::Float64  = 0.64171e24 # Mass in kg
        p::Float64 = 636.0 # Surface pressure in Pascals
        k::Float64 = 1.898e-4 # Chapman heating coefficient, kg^0.5/m
        ω::SVector{3, Float64} = SVector{3, Float64}(0.0, 0.0, 7.08823596e-5) # Angular velocity vector in rad/s
        μ::Float64 = MARS_MU_M3S2 # Standard gravitational parameter in m^3/s^2
        J2::Float64 = 1.96045e-3 # J2 coefficient
        g_ref::Float64 = 3.72076 # Standard gravity in m/s^2
        ρ_ref::Float64 = 8.7489231e-7 # Sea level atmospheric density in kg/m^3
        h_ref::Float64 = 90.0e3 # Reference altitude for exponential atmosphere in meters
        H::Float64 = 6.308278108e3 # Scale height for exponential atmosphere in meters
        R::Float64 = 188.92 # Specific gas constant for CO2 in J/(kg*K)
        T_ref::Float64 = 150.0 # Reference temperature for exponential atmosphere in K
        γ::Float64 = 1.33 # Ratio of specific heats for CO2
        T::Float64 = 150.0 # Surface temperature in K
        μ_fluid::Float64 = 13.06e-6 # Dynamic viscosity of CO2 in Pa*s
        Lz::Float64 = -4.5e-3 # Vertical temperature gradient in K/m for calculating temperature at altitude
        α::Float64 = deg2rad(317.68143) # Right-ascension of north pole
        δ::Float64 = deg2rad(52.88650) # Declination of north pole
        L_PI::MMatrix{3, 3, Float64} = MMatrix{3, 3, Float64}(zeros(3, 3)) # Rotation matrix from J2000 to planet-fixed frame, function of time
        topography_workspace::TopographyHarmonicsWorkspace = TopographyHarmonicsWorkspace() # Workspace for calculating topography harmonics
        polyfit_coeffs::SVector{21, Float64} = SVector{21, Float64}(-3.691310097181554e-58, 5.819173546214448e-54, -3.9285937578286423e-50, 1.4222601230188116e-46, -2.606951392190571e-43, 3.2943551967480965e-41, 9.394166176413728e-37, -1.7651753457891617e-33, -5.79069281873952e-31, 8.639557954110502e-27, -1.991207114225621e-23, 2.7207390647640917e-20, -2.5611296697872007e-17, 1.7386922029136165e-14, -8.619727907575625e-12, 3.1040218147963276e-09, -7.949080301839893e-07, 0.00013834108975291533, -0.014729001168514675, 0.6707044510751348, -19.414578139119545)
    end # struct Mars

    @kwdef struct Venus <: AbstractPlanet
        name::String = "Venus" # Name of the planet
        Rp_e::Float64 = 6.0518e6 # Equatorial radius in meters
        Rp_p::Float64 = 6.0518e6 # Polar radius in meters
        Rp_m::Float64 = 6.0518e6 # Mean radius in meters
        mass::Float64  = 4.8685e24 # Mass in kg
        p::Float64 = 9.2e6 # Surface pressure in Pascals
        k::Float64 = 1.896e-4 # Chapman heating coefficient, kg^0.5/m
        ω::SVector{3, Float64} = SVector{3, Float64}(0.0, 0.0, -2.99e-7) # Angular velocity vector in rad/s
        μ::Float64 = 3.24858599e14 # Standard gravitational parameter in m^3/s^2
        J2::Float64 = 4.458e-6 # J2 coefficient
        g_ref::Float64 = 8.87 # Standard gravity in m/s^2
        ρ_ref::Float64 = 65.0 # Sea level atmospheric density in kg/m^3
        h_ref::Float64 = 0.0 # Reference altitude for exponential atmosphere in meters
        H::Float64 = 15.9e3 # Scale height for exponential atmosphere in meters
        R::Float64 = 188.92 # Specific gas constant in J/(kg*K)
        T_ref::Float64 = 100.0 # Reference temperature in K
        γ::Float64 = 1.2857 # Ratio of specific heats
        T::Float64 = 100.0 # Surface temperature in K
        μ_fluid::Float64 = 2.0e-6 # Dynamic viscosity in Pa*s
        Lz::Float64 = -10.7e-3 # Vertical temperature gradient in K/m
        α::Float64 = deg2rad(272.76) # Right-ascension of north pole
        δ::Float64 = deg2rad(67.16) # Declination of north pole
        L_PI::MMatrix{3, 3, Float64} = MMatrix{3, 3, Float64}(zeros(3, 3))
        topography_workspace::TopographyHarmonicsWorkspace = TopographyHarmonicsWorkspace()
        polyfit_coeffs::Vector{Float64} = [1.295014716586507e-57, -1.920381283790201e-53, 1.2024671159968765e-49, -3.931503383921753e-46, 5.985870736864543e-43, 2.115956905107091e-40, -2.4659597875857534e-36, 3.0591710987549437e-33, 3.951465781537392e-30, -1.8949093746237393e-26, 3.123829612747949e-23, -2.928033666820754e-20, 1.5168683041510048e-17, -1.5135241597177884e-15, -3.865230229956326e-12, 3.1328117105612896e-9, -1.2501690556294552e-6, 0.00028978339946121796, -0.03741075092352375, 2.149847471180469, -43.08275565785116]
    end # struct Venus

    @kwdef struct Titan <: AbstractPlanet
        name::String = "Titan" # Name of the planet
        Rp_e::Float64 = 2.575e6 # Equatorial radius in meters
        Rp_p::Float64 = 2.575e6 # Polar radius in meters
        Rp_m::Float64 = 2.575e6 # Mean radius in meters
        mass::Float64  = 1.3452e23 # Mass in kg
        p::Float64 = 146.7 # Surface pressure in Pascals
        k::Float64 = 1.74e-4 # Chapman heating coefficient, kg^0.5/m
        ω::SVector{3, Float64} = SVector{3, Float64}(0.0, 0.0, 4.56068e-6) # Angular velocity vector in rad/s (IAU rate in SPICE pck00011, 22.5769768 deg/day)
        μ::Float64 = 8.981e12 # Standard gravitational parameter in m^3/s^2
        J2::Float64 = 3.15e-5 # J2 coefficient
        g_ref::Float64 = 1.352 # Standard gravity in m/s^2
        ρ_ref::Float64 = 5.3 # Sea level atmospheric density in kg/m^3
        h_ref::Float64 = 0.0 # Reference altitude for exponential atmosphere in meters
        H::Float64 = 21.0e3 # Scale height for exponential atmosphere in meters
        R::Float64 = 290.0 # Specific gas constant in J/(kg*K)
        T_ref::Float64 = 94.0 # Reference temperature in K
        γ::Float64 = 1.3846 # Ratio of specific heats
        T::Float64 = 94.0 # Surface temperature in K
        μ_fluid::Float64 = 0.0 # Dynamic viscosity in Pa*s
        Lz::Float64 = -1.352e-3 # Vertical temperature gradient in K/m
        α::Float64 = deg2rad(39.4827) # Right-ascension of north pole
        δ::Float64 = deg2rad(83.4279) # Declination of north pole
        L_PI::MMatrix{3, 3, Float64} = MMatrix{3, 3, Float64}(zeros(3, 3))
        topography_workspace::TopographyHarmonicsWorkspace = TopographyHarmonicsWorkspace()
        polyfit_coeffs::Vector{Float64} = [1.7989756686197253e-58, -2.7298975030491325e-54, 1.7620522402686604e-50, -6.025021166267467e-47, 1.0056316643424087e-43, 9.494104496406468e-42, -3.8472088727076255e-37, 6.051435602297366e-34, 4.074478639170247e-31, -3.244699052533356e-27, 6.66877802035039e-24, -8.360025139024445e-21, 7.301165978344981e-18, -4.650857357165472e-15, 2.1978197729328097e-12, -7.705014392936314e-10, 1.9713879988437584e-7, -3.551889476633975e-5, 0.004248542489215875, -0.3277965440319509, 8.128293001726805]
    end # struct Titan

    @kwdef struct Moon <: AbstractPlanet
        name::String = "Moon"
        Rp_e::Float64 = 1.7374e6
        Rp_p::Float64 = 1.7360e6
        Rp_m::Float64 = 1.7374e6
        mass::Float64 = 7.346e22
        p::Float64 = 0.0
        k::Float64 = 0.0
        ω::SVector{3, Float64} = SVector{3, Float64}(0.0, 0.0, 2.6617e-6)
        μ::Float64 = 4.902799e12
        J2::Float64 = 2.027e-4
        g_ref::Float64 = 1.62
        ρ_ref::Float64 = 0.0
        h_ref::Float64 = 0.0
        H::Float64 = 0.0
        R::Float64 = 0.0
        T_ref::Float64 = 0.0
        γ::Float64 = 0.0
        T::Float64 = 0.0
        μ_fluid::Float64 = 0.0
        Lz::Float64 = 0.0
        α::Float64 = 0.0
        δ::Float64 = 0.0
        L_PI::MMatrix{3, 3, Float64} = MMatrix{3, 3, Float64}(zeros(3, 3))
        topography_workspace::TopographyHarmonicsWorkspace = TopographyHarmonicsWorkspace()
        polyfit_coeffs::Vector{Float64} = [0.0]
    end # struct Moon

    @inline function _furnsh_required(spice_path::String, relpath::String)
        kernel_path = joinpath(spice_path, relpath)
        isfile(kernel_path) || throw(ArgumentError("Required SPICE kernel not found: $kernel_path"))
        _furnsh_once(kernel_path)
        return kernel_path
    end

    function _furnsh_first_existing(spice_path::String, relpaths::NTuple{N, String}) where {N}
        for relpath in relpaths
            kernel_path = joinpath(spice_path, relpath)
            if isfile(kernel_path)
                _furnsh_once(kernel_path)
                return kernel_path
            end
        end
        throw(ArgumentError("Unable to find required SPICE kernel in $(spice_path). Tried: $(join(relpaths, ", "))"))
    end

    function _furnsh_first_existing_if_available(spice_path::String, relpaths::NTuple{N, String}) where {N}
        for relpath in relpaths
            kernel_path = joinpath(spice_path, relpath)
            if isfile(kernel_path)
                _furnsh_once(kernel_path)
                return kernel_path
            end
        end
        return nothing
    end

    @inline function _spice_body_pool_name(planet_name::String)::String
        return planet_name == "Moon" ? "MOON" : uppercase(planet_name)
    end

    @inline function _spice_body_radii_m(planet_name::String)::NTuple{3, Float64}
        radii_km = lock(_SPICE_BODY_LOCK) do
            bodvrd(_spice_body_pool_name(planet_name), "RADII")
        end
        return (radii_km[1] * 1e3, radii_km[2] * 1e3, radii_km[3] * 1e3)
    end

    @inline function _spice_body_gm_m3s2(planet_name::String)::Float64
        gm_km3s2 = lock(_SPICE_BODY_LOCK) do
            bodvrd(_spice_body_pool_name(planet_name), "GM")
        end
        return gm_km3s2[1] * 1e9
    end

    # The GM set that belongs to each planetary ephemeris, by DE number. DE431
    # shares DE430's constants and DE441 DE440's. DE421 and DE442 have no NAIF
    # GM kernel here, and DE430/DE431 and DE440/DE441 kernels are the only ones
    # NAIF publishes in the `gm_deXXX.tpc` form, so those DEs take the fallback.
    const _GM_KERNEL_FOR_DE = Dict{Int, String}(
        403 => "de_403_masses.tpc",
        430 => "gm_de431.tpc", 431 => "gm_de431.tpc",
        440 => "gm_de440.tpc", 441 => "gm_de440.tpc",
    )
    # Public NAIF GM kernels bundled with the repository, for SPICE trees that
    # lack them (the GRAM bundle has only de_403_masses.tpc).
    const _BUNDLED_GM_DIR = normpath(joinpath(@__DIR__, "..", "..", "..", "..", "data", "planets", "spice"))
    # The loaded DE's basename and the GM kernel that matched it (`nothing` when
    # none did). Written at planet construction under the SPICE body lock.
    const _GM_MATCH = Ref{@NamedTuple{de::String, kernel::Union{Nothing, String}}}((de = "", kernel = nothing))
    const _GM_WARNED = Set{Tuple{String, String}}()
    const _GM_WARNED_LOCK = ReentrantLock()

    function _gm_kernel_name(planetary_kernel::AbstractString)::Union{Nothing, String}
        de = match(r"^de(\d+)", lowercase(basename(planetary_kernel)))
        return de === nothing ? nothing : get(_GM_KERNEL_FOR_DE, parse(Int, de[1]), nothing)
    end

    # Furnish the GM kernel that matches `planetary_kernel`. With no match, furnish
    # the first legacy kernel found, as before, and record that nothing matched.
    function _gravity_constants_kernel_if_available(spice_path::String, planetary_kernel::AbstractString)
        name = _gm_kernel_name(planetary_kernel)
        if name !== nothing
            for dir in (joinpath(spice_path, "pck"), _BUNDLED_GM_DIR)
                kernel_path = joinpath(dir, name)
                if isfile(kernel_path)
                    _furnsh_once(kernel_path)
                    _GM_MATCH[] = (de = basename(planetary_kernel), kernel = kernel_path)
                    return kernel_path
                end
            end
        end
        _GM_MATCH[] = (de = basename(planetary_kernel), kernel = nothing)
        for relpath in ("pck/de_403_masses.tpc", "pck/gm_de440.tpc", "pck/gm_de441.tpc",
                        "pck/gm_de431.tpc", "pck/gm_de430.tpc")
            kernel_path = joinpath(spice_path, relpath)
            if isfile(kernel_path)
                _furnsh_once(kernel_path)
                return kernel_path
            end
        end
        return nothing
    end

    function _warn_gm_fallback(body::String, value_m3s2::Float64)
        de = _GM_MATCH[].de
        key = (body, de)
        first = lock(_GM_WARNED_LOCK) do
            key in _GM_WARNED ? false : (push!(_GM_WARNED, key); true)
        end
        first || return nothing
        @warn "No GM kernel matches $(isempty(de) ? "the loaded ephemeris" : de) for $body; " *
            "using $value_m3s2 m^3/s^2 (a built-in value, not from a GM kernel)."
        return nothing
    end

    # GM (m^3/s^2) of a SPICE body id from the kernel pool, or `nothing` when the
    # loaded DE has no matching GM kernel or the pool lacks the body.
    function _matched_gm_m3s2(body_id::String)::Union{Nothing, Float64}
        _GM_MATCH[].kernel === nothing && return nothing
        return try
            lock(_SPICE_BODY_LOCK) do
                bodvrd(body_id, "GM")[1] * 1e9
            end
        catch
            nothing
        end
    end

    # GM of the planet that follows the loaded DE, else the built-in value with a warning.
    function _gm_or_fallback(planet_name::String)::Float64
        gm = _matched_gm_m3s2(_spice_body_pool_name(planet_name))
        gm === nothing || return gm
        gm = if planet_name == "Earth"
            EARTH_MU_M3S2
        elseif planet_name == "Mars"
            MARS_MU_M3S2
        else
            something(try _spice_body_gm_m3s2(planet_name) catch; nothing end,
                      getfield(@__MODULE__, Symbol(planet_name))().μ)
        end
        _warn_gm_fallback(planet_name, gm)
        return gm
    end

    # NAIF ids of the bodies a third-body force can name. The planets beyond Earth
    # are queried as barycenters, so they take the barycenter GM.
    const _THIRD_BODY_GM_ID = Dict{String, String}(
        "sun" => "10", "mercury" => "199", "venus" => "299", "earth" => "399", "moon" => "301",
        "mars" => "4", "jupiter" => "5", "saturn" => "6", "uranus" => "7", "neptune" => "8",
        "pluto" => "9", "titan" => "606",
    )

    # Third-body GM (m^3/s^2) of `key` (lowercase body name) from the loaded DE's
    # GM kernel, or `nothing` when none matched.
    _third_body_gm_m3s2(key::String)::Union{Nothing, Float64} =
        haskey(_THIRD_BODY_GM_ID, key) ? _matched_gm_m3s2(_THIRD_BODY_GM_ID[key]) : nothing

    function _spice_backed_planet_kwargs(planet_name::String)
        rp_e, rp_p_2, rp_p = _spice_body_radii_m(planet_name)
        return Dict{Symbol, Any}(
            :Rp_e => rp_e,
            :Rp_p => rp_p,
            :Rp_m => (rp_e + rp_p_2 + rp_p) / 3.0,
            :μ => _gm_or_fallback(planet_name),
        )
    end

    @inline function _planetary_kernel_override_relpath()::String
        return strip(get(ENV, "SPACEAGORA_SPICE_PLANETARY_KERNEL_RELPATH", ""))
    end

    # Overrides are a process/kernel-pool policy. Freeze their ordered paths at
    # the first constructor, including the empty default, before cache lookup.
    # Changing policy requires a fresh process or kclear() plus cache reset.
    function _check_pck_override_policy!(spice_path::String)
        raw = strip(get(ENV, "SPACEAGORA_SPICE_PCK_OVERRIDES", ""))
        paths = String[]
        for tok in split(raw, ',')
            value = String(strip(tok))
            isempty(value) && continue
            path = abspath(isabspath(value) ? value : joinpath(spice_path, value))
            isfile(path) || throw(ArgumentError("SPACEAGORA_SPICE_PCK_OVERRIDES: kernel not found: $path"))
            path in paths || push!(paths, path)
        end
        previous = _PCK_OVERRIDE_PATHS[]
        previous === nothing || previous == paths || throw(ArgumentError(
            "SPACEAGORA_SPICE_PCK_OVERRIDES changed after planet construction; " *
            "use a fresh process, or SPICE.kclear() followed by _reset_furnished_kernels!()."))
        _PCK_OVERRIDE_PATHS[] = paths
        return paths
    end

    # Call after ALL standard kernels. Another body's constructor can load new
    # PCK/frame constants, so reapply the ordered overrides after that happens.
    # Unload first to keep repeated construction from growing CSPICE's table.
    # Binary PCK data still precede text PCK data, irrespective of load order.
    function _furnsh_pck_overrides(spice_path::String)
        paths = _check_pck_override_policy!(spice_path)
        isempty(paths) && return nothing
        _PCK_APPLIED_KERNEL_COUNT[] == length(_FURNISHED_KERNELS) && return nothing
        for path in reverse(paths)
            if path in _FURNISHED_KERNELS
                unload(path)
                _SPICE_KERNEL_POOL_GENERATION[] += UInt(1)
                delete!(_FURNISHED_KERNELS, path)
            end
        end
        for path in paths
            _furnsh_once(path)
        end
        _PCK_APPLIED_KERNEL_COUNT[] = length(_FURNISHED_KERNELS)
        return nothing
    end

    function _furnsh_planetary_kernel(spice_path::String)
        override_relpath = _planetary_kernel_override_relpath()
        if !isempty(override_relpath)
            return _furnsh_required(spice_path, override_relpath)
        end
        return _furnsh_first_existing(
            spice_path,
            (
                "spk/planets/de430.bsp",
                "spk/planets/de421.bsp",
                "spk/planets/de442s.bsp",
                "spk/planets/de442.bsp",
                "spk/planets/de440s.bsp",
                "spk/planets/de440_GRAM.bsp"
            )
        )
    end

    # GRAM's satellite-system SPKs (mar097_GRAM, sat441_GRAM) also carry Sun,
    # Earth-Moon barycenter and planet-barycenter segments. CSPICE answers
    # overlapping SPK data from the last-loaded file, so without the reload below
    # they would replace the planetary kernel's ephemeris for every later case in
    # the process, and a case's third-body forces would depend on whether a Mars or
    # Titan case ran before it. Reloading the planetary kernel keeps it in charge
    # of the bodies it covers; the satellite SPK still supplies the rest.
    function _furnsh_satellite_system_kernel(spice_path::String, relpaths::NTuple{N, String}) where {N}
        _furnsh_first_existing(spice_path, relpaths)
        planetary = abspath(_furnsh_planetary_kernel(spice_path))
        unload(planetary)
        _SPICE_KERNEL_POOL_GENERATION[] += UInt(1)
        delete!(_FURNISHED_KERNELS, planetary)
        _furnsh_once(planetary)
        return nothing
    end

    @inline function _furnsh_mars_system_kernel(spice_path::String)
        return _furnsh_satellite_system_kernel(
            spice_path,
            (
                "spk/satellites/mar097_GRAM.bsp",
                "spk/satellites/mar097.bsp",
            )
        )
    end

    function _furnsh_mars_pck(spice_path::String)
        # Always try to load a modern generic text PCK first so the standard
        # Mars frame constants are available from the starter-pack bundle.
        for relpath in ("pck/pck00011.tpc", "pck/pck00010.tpc")
            kernel_path = joinpath(spice_path, relpath)
            if isfile(kernel_path)
                _furnsh_once(kernel_path)
                return kernel_path
            end
        end

        # Backward-compatible fallback for older SPICE bundles that only ship the
        # pck00008 Mars data plus the local quadratic M2 correction patch.
        _furnsh_required(spice_path, "pck/pck00008.tpc")
        return _furnsh_required(spice_path, "pck/mars_iau2000_m2_quadratic_patch.tpc")
    end

    @inline function _spice_body_fixed_frame(planet_name::String)::String
        return planet_name == "Moon" ? MOON_BODY_FIXED_FRAME[] : lock(_SPICE_BODY_LOCK) do
            _, resolved_frame = cnmfrm(planet_name)
            resolved_frame
        end
    end

    # Constructors
    #
    # `Earth("", spice_path)` / `Mars(...)` / etc. are called pervasively across the
    # codebase (case builders, Monte Carlo sample loops, test setup) with the same
    # `(topo_harmonics_file, spice_path)` pair every time within a process. The
    # `topo_harmonics_file` argument is currently inert everywhere: `TopographyHarmonicsWorkspace!`
    # (below) is the only thing that ever mutates a planet after construction, and no
    # caller in this codebase invokes it (every call site passes `topo_harmonics_file=""`
    # and the call is commented out in each constructor). That makes these constructors
    # pure for any given key, so — on top of `_furnsh_once` making repeat kernel loads a
    # no-op — cache the constructed planet itself: repeat calls become a `Dict` lookup
    # instead of a `SPICE_LOCK`-guarded `bodvrd` FFI round trip (Mars/Venus/Titan/Moon) or
    # kernel-existence probing (all five). This matters most for Monte Carlo sample loops,
    # which build a fresh mission config (and therefore a fresh planet) per trial, all
    # serialized on the same global lock when run multi-threaded.
    #
    # NOTE: this assumes the cached planet is never mutated after construction (callers get
    # copies that own their `L_PI`, below). If
    # `TopographyHarmonicsWorkspace!` is ever wired back up for a real caller, this cache
    # needs revisiting — every consumer of a given key would be sharing one mutable
    # workspace.
    # A run writes its planet's `L_PI` at every accepted step (the planet-frame
    # callback) and later code reads it, so two runs that share one planet
    # corrupt each other's frame when they overlap, as threads of one process do.
    # Every call therefore returns a planet of its own that shares everything
    # with the cached one except `L_PI`; the cached planet itself is never handed out.
    function _planet_with_own_frame(planet::T) where {T}
        return T(ntuple(i -> fieldname(T, i) === :L_PI ? copy(getfield(planet, i)) : getfield(planet, i), fieldcount(T))...)
    end

    const _EARTH_CACHE = Dict{Tuple{String, String}, Earth}()
    const _MARS_CACHE  = Dict{Tuple{String, String}, Mars}()
    const _VENUS_CACHE = Dict{Tuple{String, String}, Venus}()
    # Cache keys use the absolute kernel path, so a relative path and the absolute
    # default that name the same folder share one entry instead of loading it twice.
    const _TITAN_CACHE = Dict{Tuple{String, String}, Titan}()
    const _MOON_CACHE  = Dict{Tuple{String, String}, Moon}()

    function Earth(topo_harmonics_file::String, spice_path::String=default_spice_path())
        key = (topo_harmonics_file, abspath(spice_path))
        return lock(_SPICE_BODY_LOCK) do
            _check_pck_override_policy!(spice_path)
            if haskey(_EARTH_CACHE, key)
                _furnsh_pck_overrides(spice_path)
                return _planet_with_own_frame(_EARTH_CACHE[key])
            end
            _furnsh_required(spice_path, "pck/pck00011.tpc")
            _furnsh_required(spice_path, "lsk/naif0012.tls")
            planetary_kernel = _furnsh_planetary_kernel(spice_path)
            _gravity_constants_kernel_if_available(spice_path, planetary_kernel)
            # The starter-pack SPICE bundle shipped in-repo may omit the high-precision
            # Earth orientation kernels. When they are absent, runtime frame transforms
            # fall back to the generic IAU_EARTH frame from pck00011.tpc.
            _furnsh_first_existing_if_available(
                spice_path,
                ("pck/earth_latest_high_prec.bpc", "pck/earth_200101_990628_predict.bpc")
            )
            _furnsh_first_existing_if_available(
                spice_path,
                (
                    "tf/earth_assoc_itrf93.tf",
                    # "fk/planets/earth_assoc_itrf93.tf",
                    # "fk/planets/earth_fixed.tf"
                )
            )
            _furnsh_pck_overrides(spice_path)
            # Only the GM comes from the pool: Earth's radii are the struct's own.
            earth = Earth(; μ=_gm_or_fallback("Earth"))
            # TopographyHarmonicsWorkspace!(topo_harmonics_file, earth)
            _EARTH_CACHE[key] = earth
            return _planet_with_own_frame(earth)
        end
    end

    function Mars(topo_harmonics_file::String, spice_path::String=default_spice_path())
        key = (topo_harmonics_file, abspath(spice_path))
        return lock(_SPICE_BODY_LOCK) do
            _check_pck_override_policy!(spice_path)
            if haskey(_MARS_CACHE, key)
                _furnsh_pck_overrides(spice_path)
                return _planet_with_own_frame(_MARS_CACHE[key])
            end
            _furnsh_mars_pck(spice_path)
            _furnsh_required(spice_path, "lsk/naif0012.tls")
            planetary_kernel = _furnsh_planetary_kernel(spice_path)
            _furnsh_mars_system_kernel(spice_path)
            _gravity_constants_kernel_if_available(spice_path, planetary_kernel)
            _furnsh_pck_overrides(spice_path)
            mars = Mars(; _spice_backed_planet_kwargs("Mars")...)
            # TopographyHarmonicsWorkspace!(topo_harmonics_file, mars)
            _MARS_CACHE[key] = mars
            return _planet_with_own_frame(mars)
        end
    end

    function Venus(topo_harmonics_file::String, spice_path::String=default_spice_path())
        key = (topo_harmonics_file, abspath(spice_path))
        return lock(_SPICE_BODY_LOCK) do
            _check_pck_override_policy!(spice_path)
            if haskey(_VENUS_CACHE, key)
                _furnsh_pck_overrides(spice_path)
                return _planet_with_own_frame(_VENUS_CACHE[key])
            end
            _furnsh_required(spice_path, "pck/pck00011.tpc")
            _furnsh_required(spice_path, "lsk/naif0012.tls")
            planetary_kernel = _furnsh_planetary_kernel(spice_path)
            _gravity_constants_kernel_if_available(spice_path, planetary_kernel)
            _furnsh_pck_overrides(spice_path)
            venus = Venus(; _spice_backed_planet_kwargs("Venus")...)
            # TopographyHarmonicsWorkspace!(topo_harmonics_file, venus)
            _VENUS_CACHE[key] = venus
            return _planet_with_own_frame(venus)
        end
    end

    function Titan(topo_harmonics_file::String, spice_path::String=default_spice_path())
        key = (topo_harmonics_file, abspath(spice_path))
        return lock(_SPICE_BODY_LOCK) do
            _check_pck_override_policy!(spice_path)
            if haskey(_TITAN_CACHE, key)
                _furnsh_pck_overrides(spice_path)
                return _planet_with_own_frame(_TITAN_CACHE[key])
            end
            # Share the modern PCK used by the other planet constructors. Loading
            # 00010 after 00011 partially overwrites Mars's nutation/precession
            # constants and can invalidate IAU_MARS in the shared SPICE pool.
            _furnsh_required(spice_path, "pck/pck00011.tpc")
            _furnsh_required(spice_path, "lsk/naif0012.tls")
            planetary_kernel = _furnsh_planetary_kernel(spice_path)
            _gravity_constants_kernel_if_available(spice_path, planetary_kernel)
            _furnsh_satellite_system_kernel(spice_path, ("spk/satellites/sat441.bsp", "spk/satellites/sat441_GRAM.bsp"))
            _furnsh_pck_overrides(spice_path)
            titan = Titan(; _spice_backed_planet_kwargs("Titan")...)
            # TopographyHarmonicsWorkspace!(topo_harmonics_file, titan)
            _TITAN_CACHE[key] = titan
            return _planet_with_own_frame(titan)
        end
    end

    # Lunar orientation must come from the same DE as the planetary SPK, because
    # each DE carries its own lunar libration. NAIF publishes principal-axes
    # kernels for DE403, DE418, DE421 and DE440 only (fk/satellites and pck
    # listings, retrieved 2026-12-20); a loaded SPK without one gets the
    # fallback below and a warning. The GRAM bundle holds the DE403, DE421 and
    # DE440 binary kernels and the DE403 and DE421 frame kernels; the DE440
    # frame kernel ships in data/planets/spice.
    #
    # Returns the kernel paths relative to the GRAM SPICE directory (`fk_in_repo`
    # false) or to data/planets/spice (true), the frame name, and whether the
    # DE has an exact match.
    function _lunar_orientation_for(planetary_kernel::AbstractString)
        de = match(r"^de(\d+)", lowercase(basename(planetary_kernel)))
        number = de === nothing ? 0 : parse(Int, de[1])
        de421 = (bpc = "spk/satellites/SPICELunaCurrentKernel.bpc", fk = "tf/SPICELunaFrameKernel.tf",
                 fk_in_repo = false, frame = "MOON_PA_DE421")
        de440 = (bpc = "spk/satellites/moon_pa_de440_200625.bpc", fk = "moon_de440_250416.tf",
                 fk_in_repo = true, frame = "MOON_PA_DE440")
        de403 = (bpc = "spk/satellites/moon_pa_de403_1950-2198.bpc", fk = "tf/moon_060721.tf",
                 fk_in_repo = false, frame = "MOON_PA_DE403")
        number == 421 && return (; de421..., exact = true)
        number == 440 && return (; de440..., exact = true)
        number == 403 && return (; de403..., exact = true)
        # NAIF has no DE405 lunar PCK; DE403's is the one from that generation.
        number == 405 && return (; de403..., exact = false)
        # NAIF describes DE442 as an update of DE440, so DE440 is its nearest match.
        number == 442 && return (; de440..., exact = false)
        # NAIF has no DE430 lunar PCK, and calls DE421 the former lunar
        # recommendation that DE430 agrees with (IOM 335-JW,DB,WF-20130722-016),
        # so DE430 takes the DE421 pair without a warning: it is the default
        # planetary kernel, and every process of a campaign would print one.
        number == 430 && return (; de421..., exact = true)
        # Unrecognized files keep the numbers that predate frame matching.
        return (; de421..., exact = false)
    end

    function _furnsh_lunar_orientation!(spice_path::String, planetary_kernel::AbstractString)
        orientation = _lunar_orientation_for(planetary_kernel)
        orientation.exact || @warn "No NAIF lunar orientation kernel matches $(basename(planetary_kernel)); " *
            "using $(orientation.frame), the nearest available." maxlog = 1
        _furnsh_required(spice_path, orientation.bpc)
        frame_kernel_dir = orientation.fk_in_repo ?
            normpath(joinpath(@__DIR__, "..", "..", "..", "..", "data", "planets", "spice")) : spice_path
        _furnsh_required(frame_kernel_dir, orientation.fk)
        MOON_BODY_FIXED_FRAME[] = orientation.frame
        return nothing
    end

    function Moon(topo_harmonics_file::String, spice_path::String=default_spice_path())
        key = (topo_harmonics_file, abspath(spice_path))
        return lock(_SPICE_BODY_LOCK) do
            _check_pck_override_policy!(spice_path)
            if haskey(_MOON_CACHE, key)
                _furnsh_pck_overrides(spice_path)
                return _planet_with_own_frame(_MOON_CACHE[key])
            end
            _furnsh_required(spice_path, "pck/pck00011.tpc")
            _furnsh_required(spice_path, "lsk/naif0012.tls")
            planetary_kernel = _furnsh_planetary_kernel(spice_path)
            _gravity_constants_kernel_if_available(spice_path, planetary_kernel)
            _furnsh_lunar_orientation!(spice_path, planetary_kernel)
            _furnsh_pck_overrides(spice_path)
            moon = Moon(; _spice_backed_planet_kwargs("Moon")...)
            _MOON_CACHE[key] = moon
            return _planet_with_own_frame(moon)
        end
    end

    # Helper functions
    
    function TopographyHarmonicsWorkspace!(topo_harmonics_file::String, planet::P) where P <: AbstractPlanet
        if topo_harmonics_file != ""
            Clm_topo, Slm_topo = read_topography_harmonics(topo_harmonics_file)
            # planet.topography_workspace = TopographyHarmonicsWorkspace()
            planet.topography_workspace.Clm = Clm_topo
            planet.topography_workspace.Slm = Slm_topo
            # Precompute the fn, gnm, hnm values for the topography function workspace
            n = 1:size(Clm_topo, 1)-1
            N = size(Clm_topo, 1)-1
            M = size(Clm_topo, 2)-1
            planet.topography_workspace.fn = @. √( ((1 + (n == 1))*(2.0*n + 1)) / (2.0*n) )
            # Preallocate matrices with 'undef' for maximum speed
            planet.topography_workspace.G = Matrix{Float64}(undef, N + 1, M + 1)
            planet.topography_workspace.H = Matrix{Float64}(undef, N + 1, M + 1)
            
            # Initialize with zeros to handle unused indices safely
            planet.topography_workspace.G .= 0.0
            planet.topography_workspace.H .= 0.0

            @inbounds for j = 1:M+1
                m = j - 1
                @inbounds for i = j+1:N+1
                    n = i - 1
                    
                    # Common denominator factor
                    den = (n + m) * (n - m)
                    
                    # Precompute Gnm
                    planet.topography_workspace.G[i, j] = sqrt(((2n + 1) * (2n - 1)) / den)

                    # Precompute Hnm (only if i > j + 1, which means n > m + 1)
                    if i > j + 1
                        num_h = (2n + 1) * (n - m - 1) * (n + m - 1)
                        den_h = (2n - 3) * den
                        planet.topography_workspace.H[i, j] = sqrt(num_h / den_h)
                    end
                end
            end

            planet.topography_workspace.Plm = Matrix{Float64}(undef, N + 1, M + 1) # Preallocate the matrix for the Associated Legendre Polynomial evaluations
        end
    end

    read_topography_harmonics(filepath::String)::Tuple{Matrix{Float64}, Matrix{Float64}} = begin
        harmonics_data = CSV.File(filepath)
        
        # Pre-initialize the Clm and Slm arrays
        total_data_size = size(harmonics_data, 1)
        degree = maximum(harmonics_data.degree[end]) + 1

        # p_class.A_topo = zeros(degree+1, degree+1) # Preallocate the matrix for the Associated Legendre Polynomial evaluations
        Clm_topo = zeros(Float64, degree, degree)
        Slm_topo = zeros(Float64, degree, degree)

        # Read in all the data from the DataFrame
        for i=1:total_data_size
            l = harmonics_data.degree[i] + 1 # Get the degree, l, from the data and convert to an index (subtract 1 because the data starts at 2nd degree coefficient)
            m = harmonics_data.order[i] + 1 # Get the order, m, from the data and convert to an index (add 1 because the data starts at 0th order coefficient)
            Clm_topo[l, m] = harmonics_data.C[i]
            Slm_topo[l, m] = harmonics_data.S[i]
        end
        return Clm_topo, Slm_topo
    end

end # module Planets
