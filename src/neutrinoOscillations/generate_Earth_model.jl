# ============================================================================
# Earth model: 2D disk, density, Z/A and electron density
# ============================================================================

"""
    generate_earth_model(cfg, planet1D)

Build the 2D electron-density model. Returns a `NamedTuple`.
"""
function generate_earth_model(cfg::NeutrinoRunConfig, planet1D)

    boxGrids = constructLocalBox(
        cfg.northPolePoint,
        cfg.Δx, cfg.Δz,
        cfg.altMin, cfg.altMax,
        cfg.horizontalMin, cfg.horizontalMax;
        centreOption = "centreOfPlanet",
        axis_angle_deg = 0.0,
    )

    conversion = realToVirtualEarthCoords(
        boxGrids.allGridsInGeoPoints,
        cfg.northPolePoint,
        cfg.northPoleInVirtualEarth;
        source_planet = :Earth,
        target_planet = :SphericalEarth,
        plane = :xz,
    )

    model1D = planet1D.my1DDSMmodel
    realSurfaceRadius = model1D.averagedPlanetRadiusInKilometer * 1e3
    realCMBRadius = model1D.averagedPlanetCMBInKilometer * 1e3

    zOverALayers = makeZOverALayers(
        icb_radius = cfg.icbRadius,
        cmb_radius = realCMBRadius,
        surface_radius = realSurfaceRadius,
        inner_core = cfg.zoa_inner_core,
        outer_core = cfg.zoa_outer_core,
        mantle = cfg.zoa_mantle,
    )

    # The grid spacing is part of the name, so another grid gets another cache.
    cacheName = "seismicModel2D_topography_$(cfg.topographyPrecisionKm)km" *
                "_dx$(cfg.Δx)_dz$(cfg.Δz)"
    seismicModel = lazyProduceOrLoad(
        cacheName,
        getParamsAndTopo,
        boxGrids.allGridsInGeoPoints,
        copy(boxGrids.effectiveRadii),
        cfg.topographyPrecisionKm,
    )
    ρHybrid = copy(seismicModel.ρ)

    # Solid Earth and ocean in the final map; StagYY water only in the mantle.
    earthMaterialMask = ρHybrid .> cfg.materialDensityThreshold
    mantleWaterMask = (boxGrids.effectiveRadii .>= realCMBRadius) .&
                      (seismicModel.ρ .> cfg.solidDensityThreshold)

    zOverAResult = getZOverAField(
        cfg.wGeodyFile,
        conversion.effectiveCoords.X,
        conversion.effectiveCoords.Y,
        boxGrids.effectiveRadii;
        layers = zOverALayers,
        water_scale = cfg.water_scale,
        water_z_over_a = cfg.water_z_over_a,
        material_mask = earthMaterialMask,
        water_mask = mantleWaterMask,
        outside = 0.0,
        rotationAngles = conversion.rotationAngles,
        interpolation_method = :polar,
        target_cmb_radius = realCMBRadius,
        target_surface_radius = planet_ellipsoid(:SphericalEarth).a,
        seam_blend_angle = deg2rad(cfg.seam_blend_angle_deg),
    )

    ZOverADry = zOverAResult.dry
    ZOverA = copy(zOverAResult.mixed)
    nₑ = electronDensity(ρHybrid, ZOverA)

    return (; boxGrids, seismicModel, ρHybrid, ZOverADry, ZOverA, nₑ,
              earthMaterialMask, mantleWaterMask)
end
