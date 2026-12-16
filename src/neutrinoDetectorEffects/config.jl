# ============================================================================
# Detector parameter structs
# ============================================================================

"""
    DetectorParameters

Abstract supertype of the parameter sets of the supported neutrino detectors.
"""
abstract type DetectorParameters end

"""
    OrcaParameters

KM3NeT/ORCA: detector effects are applied with a precomputed (sparse) response
matrix that maps the flattened true tensor `true_shape` onto `reco_shape`.
"""
Base.@kwdef struct OrcaParameters <: DetectorParameters

    # File downloaded from https://opendata.km3net.de/dataset.xhtml?persistentId=doi:10.5072/FK2/Y0UXVW,
    # Oscillation Analysis ORCA433kt-y / ORCA 6, https://arxiv.org/pdf/2408.07015.
    response_file::String = joinpath("../..", "dataInput", "NeutrinoDetectorEffects",
                                     "response_matrix_ORCA.jld2")

    # True tensor: (cosθ, E, particle ID, interaction type), 
    # where "particle ID": 12 (nue), 14 (numu), 16 (nutau), negative for antineutrinos,
    # and "interaction type": 0 for NC, 1 for CC.
    # Reco tensor: (E, cosθ, class),
    # where "class": 1 (High Purity Tracks), 2 (Showers), 3 (Low Purity Tracks).
    true_shape::NTuple{4, Int} = (40, 80, 6, 2)
    reco_shape::NTuple{3, Int} = (15, 20, 3)

    # Reconstructed binning.
    energy_edges_reco::Vector{Float64} = [
        2.0, 2.95752, 4.37345, 5.3183, 6.46727, 7.86447, 9.56352, 11.6296,
        14.1421, 17.1974, 20.9128, 25.4308, 30.9249, 55.6102, 100.0, 1000.0,
    ]
    cosθ_edges_reco::Vector{Float64} = collect(range(-1.0, 1.0, length = 21))

    # Names of the 3 reconstructed event classes (rename as appropriate).
    class_names::Vector{String} = ["HPT", "Shower", "LPT"]
end

"""
    DuneParameters

DUNE: not implemented yet.
"""
Base.@kwdef struct DuneParameters <: DetectorParameters
end

"""
    HyperKParameters

HyperK: not implemented yet.
"""
Base.@kwdef struct HyperKParameters <: DetectorParameters
end

# Associate to each detector the corresponding parameter set subtype.
const DETECTOR_2_PARAMSTYPE = Dict{Symbol, Type{<:DetectorParameters}}(
    :Orca   => OrcaParameters,
    :Dune   => DuneParameters,
    :HyperK => HyperKParameters,
)

# ============================================================================
# Defaults
# ============================================================================

const DEFAULT_DETECTOR        = Ref{Symbol}(:Orca)
const DEFAULT_DETECTOR_PARAMS = Ref{DetectorParameters}(OrcaParameters())

"""
    set_default_detector!(detector::Symbol)

Set the default detector model and its parameters (default=Orca). 

# Returns
A `NamedTuple` `(; detector, params)`.
"""
function set_default_detector!(detector::Symbol=:Orca)
    haskey(DETECTOR_2_PARAMSTYPE, detector) ||
        throw(ArgumentError("Unsupported detector $(repr(detector)). " *
                            "Valid: $(collect(keys(DETECTOR_2_PARAMSTYPE)))."))
    params = DETECTOR_2_PARAMSTYPE[detector]()
    DEFAULT_DETECTOR[]        = detector
    DEFAULT_DETECTOR_PARAMS[] = params
    return (; detector=DEFAULT_DETECTOR[], params=DEFAULT_DETECTOR_PARAMS[])
end



