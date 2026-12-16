# ============================================================================
# Main function
# ============================================================================

"""
    produce_detector_response()

"""
produce_detector_response(bin_centers_arrays::NamedTuple{names, <:NTuple{2, AbstractVector{<:Real}}}) where {names} =
    produce_detector_response(Dict{String, Any}("bin_centers_arrays" => bin_centers_arrays))

function produce_detector_response(user_params::Dict{String, Any})

    # Make sure that user_params contains the bin centers.
    haskey(user_params, "bin_centers_arrays") ||
        throw(ArgumentError("The key \"bin_centers_arrays\" is required."))

    # Pick the detector and parameter set.
    if haskey(user_params, "detector")
        # TODO model  = _validate_neutrino_flux_model(Symbol(uppercasefirst(lowercase(string(user_params["detector"])))))
        detector = user_params["detector"]
        params   = DETECTOR_2_PARAMSTYPE[detector]() 
    else
        detector = DEFAULT_DETECTOR[]
        params   = DEFAULT_DETECTOR_PARAMS[]          
    end

    backend_params = Dict{String, Any}()
    backend_params["detector"]           = detector
    backend_params["params"]             = params
    backend_params["bin_centers_arrays"] = user_params["bin_centers_arrays"]
    # TODO backend_params["bin_centers_arrays"] = _validate_flux_binning(user_params["bin_centers_arrays"], model)

    # Produce and return detector response matrix.
    if detector === :Orca
        response = _produce_orca_response_matrix(params)
    elseif detector === :Dune
        response = _produce_dune_response_matrix(params)
    else  # :HyperK
        response = _produce_hyperk_response_matrix(params)
    end

    return response
end

