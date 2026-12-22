# ============================================================================
# Configuration: local input files and constants
# Expected location: <flexopt_root>/src/neutrinoFlux/neutrino_config.jl
# ============================================================================

# Local geodynamical files (defines `geody_files`).
let localConfig = normpath(joinpath(@__DIR__, "..", "..", "notebooks",
                                    "neutrinoPropagation_local.jl"))
    isfile(localConfig) || error("Copy neutrinoPropagation.config.example.jl to " *
        "neutrinoPropagation_local.jl and set your local geodynamical files.")
    include(localConfig)
end
all(isfile, geody_files) ||
    error("At least one file configured in neutrinoPropagation_local.jl does not exist.")

"""
    NeutrinoRunConfig(; kwargs...)

All constants of the run. Lengths are in metres unless the name says otherwise.
Override any of them by keyword, e.g. `NeutrinoRunConfig(Δx = 10e3, Δz = 10e3)`.
"""
Base.@kwdef struct NeutrinoRunConfig
    # Geodynamical input (only the water file is used by the current Earth model)
    wGeodyFile::String = geody_files.water

    # 2D Cartesian disk
    Δx::Float64 = 5e3
    Δz::Float64 = 5e3
    altMin::Float64 = -6400e3
    altMax::Float64 = 6400e3
    horizontalMin::Float64 = -6400e3
    horizontalMax::Float64 = 6400e3

    # Virtual Earth rotation
    northPolePoint::Any = GeoPoint(90.0, 0.0)
    northPoleInVirtualEarth::Any = GeoPoint(30.0, 0.0)

    # Layers and Z/A
    icbRadius::Float64 = 1_221_500.0
    zoa_inner_core::Float64 = 0.466
    zoa_outer_core::Float64 = 0.466
    zoa_mantle::Float64 = 0.496
    water_scale::Float64 = 1.0
    water_z_over_a::Float64 = 5 / 9
    seam_blend_angle_deg::Float64 = 2.0

    # Density thresholds
    materialDensityThreshold::Float64 = 0.01
    solidDensityThreshold::Float64 = 1.0      # excludes water and air

    topographyPrecisionKm::Float64 = 5.0

    # Detector (latitude, longitude in degrees, altitude in metres)
    detectorPoint::Any = GeoPoint(36.296761, 15.978403; alt = -2500.0)
    modifiedLongitude2Disk::Float64 = 0.0     # 0.0 or 180.0 (mirrored disk)

    # Ray sampling
    Δbaseline::Float64 = 100e3
    boundary_tolerance::Float64 = 10.0

    # Oscillation
    referenceZOverA::Float64 = 0.5
end
