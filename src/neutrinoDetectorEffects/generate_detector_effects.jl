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

    # Produce and return detector response matrix.
    if detector === :Orca
        response = _produce_orca_response_matrix(backend_params)
    elseif detector === :Dune
        response = _produce_dune_response_matrix(backend_params)
    else  # :HyperK
        response = _produce_hyperk_response_matrix(backend_params)
    end

    return response
end

# ============================================================================
# ORCA
# ============================================================================

function _produce_orca_response_matrix(p::OrcaParameters, nuflux, nuprobs, anuprobs)

    # True tensor, flattened in the same order as the response matrix rows.
    truth = _orca_truth_tensor(nuflux, nuprobs, anuprobs)
    size(truth) == p.true_shape ||
        throw(DimensionMismatch("True tensor has size $(size(truth)); " *
                                "the ORCA response matrix expects $(p.true_shape)."))

    # Response matrix: (n_true, n_reco).
    R = _load_response_matrix(p.response_file)
    size(R) == (prod(p.true_shape), prod(p.reco_shape)) ||
        throw(DimensionMismatch("Response matrix has size $(size(R)); " *
                                "expected $((prod(p.true_shape), prod(p.reco_shape)))."))

    # Apply the detector.
    counts = reshape(R' * vec(truth), p.reco_shape)

    E_edges, c_edges = p.energy_edges_reco, p.cosθ_edges_reco
    (length(E_edges) - 1, length(c_edges) - 1) == p.reco_shape[1:2] ||
        throw(DimensionMismatch("Reconstructed bin edges do not match `reco_shape`."))

    return (;
        detector     = :Orca,
        counts,
        energy_edges = E_edges,
        energy_centers = sqrt.(E_edges[1:end-1] .* E_edges[2:end]),   # geometric
        cosθ_edges   = c_edges,
        cosθ_centers = (c_edges[1:end-1] .+ c_edges[2:end]) ./ 2,     # arithmetic
        class_names  = p.class_names,
    )
end

"""
    _orca_truth_tensor(nuflux, nuprobs, anuprobs)

Build the true tensor `(nθ, nE, 6, 2)` that the ORCA response matrix acts on.

- Third index: `(ν̄τ, ν̄μ, ν̄e, νe, νμ, ντ)`.
- Fourth index: 1 = NC, 2 = CC. As in the original analysis, the NC flux
  (all flavours, unoscillated) goes into the ν̄μ and νμ slots.
"""
function _orca_truth_tensor(nuflux, nuprobs, anuprobs)

    νe,  νμ,  ντ  = _oscillated_fluxes(nuflux["Nue_flux"],     nuflux["NuMu_flux"],     nuprobs)
    aνe, aνμ, aντ = _oscillated_fluxes(nuflux["AntiNue_flux"], nuflux["AntiNuMu_flux"], anuprobs)

    nθ, nE = size(νe)
    truth  = zeros(Float64, nθ, nE, 6, 2)

    # CC
    for (i, φ) in enumerate((aντ, aνμ, aνe, νe, νμ, ντ))
        truth[:, :, i, 2] .= φ
    end

    # NC
    truth[:, :, 2, 1] .= nuflux["AntiNue_flux"]' .+ nuflux["AntiNuMu_flux"]'
    truth[:, :, 5, 1] .= nuflux["Nue_flux"]'     .+ nuflux["NuMu_flux"]'

    return truth
end

"""
    _oscillated_fluxes(φe, φμ, probs)

Return the `(νe, νμ, ντ)` fluxes at the detector, each of shape `(nθ, nE)`.
Below the first `nE_osc = size(probs, 2)` energies the original flavours are
mixed with `probs`; above, they are left unoscillated (no ντ).
"""
function _oscillated_fluxes(φe::AbstractMatrix, φμ::AbstractMatrix, probs)

    nE, nθ = size(φe)
    n      = size(probs, 2)
    size(probs, 1) == nθ ||
        throw(DimensionMismatch("Probabilities have $(size(probs, 1)) angles; flux has $nθ."))
    n <= nE || throw(DimensionMismatch("Probabilities cover more energies than the flux."))

    osc(β) = φe[1:n, :]' .* probs[:, :, 1, β] .+ φμ[1:n, :]' .* probs[:, :, 2, β]
    rest   = (φe[n+1:end, :]', φμ[n+1:end, :]', zeros(nθ, nE - n))

    return ntuple(β -> hcat(osc(β), rest[β]), 3)
end

# Loading the response matrix is slow, so keep it in memory.
const _RESPONSE_CACHE = Dict{String, Any}()

function _load_response_matrix(file::AbstractString)
    return get!(_RESPONSE_CACHE, abspath(file)) do
        isfile(file) || throw(ArgumentError("Response matrix not found: $file"))
        load(file, "response_matrix")
    end
end

# ============================================================================
# DUNE
# ============================================================================

_detector_events(::DuneParameters, args...) =
    error("Detector :Dune is not yet implemented.")