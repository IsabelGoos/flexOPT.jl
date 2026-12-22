# ============================================================================
# Ray paths and oscillation probabilities
# ============================================================================

"""
    sample_electron_paths(cfg, earth, bin_centers_arrays)

Sample nₑ along each incoming ray, from the topographic surface to the detector.
"""
function sample_electron_paths(cfg::NeutrinoRunConfig, earth, bin_centers_arrays)
    grid = earth.boxGrids.allGridsInCartesian
    xPathCoordinates = [point.xz[1] for point in grid[:, 1]]
    zPathCoordinates = [point.xz[2] for point in grid[1, :]]

    detectorFlat = GeoPoint(
        cfg.detectorPoint.lat,
        cfg.modifiedLongitude2Disk;
        alt = cfg.detectorPoint.alt,
    )
    detectorLocal = SVector(detectorFlat.ecef[1], detectorFlat.ecef[3])

    return creationPaths(
        earth.nₑ,
        xPathCoordinates,
        zPathCoordinates,
        detectorLocal,
        bin_centers_arrays;
        Δbaseline = cfg.Δbaseline,
        material_mask = earth.earthMaterialMask,
        modifiedLongitude2Disk = cfg.modifiedLongitude2Disk,
        center = (0.0, 0.0),
        boundary_search_step = min(cfg.Δx, cfg.Δz) / 2,
        boundary_tolerance = cfg.boundary_tolerance,
    )
end

"""
    compute_oscillation_probabilities(bin_centers_arrays, energies, planet1D;
                                      cfg, earth, osc)

Returns `(; nuprobs, anuprobs, paths, earth)`. Pass `earth` from a previous
result to avoid rebuilding the Earth model. It must come from the same `cfg`.
"""
function compute_oscillation_probabilities(
    bin_centers_arrays, planet1D;
    cfg::NeutrinoRunConfig = NeutrinoRunConfig(),
    earth = nothing,
    osc = set_oscillation_parameters(),
)
    earth = isnothing(earth) ? generate_earth_model(cfg, planet1D) : earth

    sampling = sample_electron_paths(cfg, earth, bin_centers_arrays)

    # nₑ = ρ (Z/A), so Pνν gets ρ_eff = nₑ / zoa_ref together with zoa = zoa_ref.
    conversion = pathsFromElectronDensity(
        sampling; reference_z_over_a = cfg.referenceZOverA)
    paths = conversion.paths

    energies = bin_centers_arrays.energies
    probabilities(anti) = Pνν(
        osc, energies, paths;
        zoa = conversion.reference_z_over_a,
        anti = anti,
        roundU_and_H = false,
    )

    nuprobs = probabilities(false)
    anuprobs = probabilities(true)

    return (; nuprobs, anuprobs, paths, earth)
end
