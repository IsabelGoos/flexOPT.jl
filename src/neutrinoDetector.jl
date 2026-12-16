module neutrinoDetector

    using JLD2, SparseArrays
    include("neutrinoDetectorEffects/config.jl")
    include("neutrinoDetectorEffects/generate_detector_effects.jl")
    export produce_detector_events, set_default_detector!
    export DEFAULT_DETECTOR, DEFAULT_DETECTOR_PARAMS





    




    using CairoMakie

    include("neutrinoDetectorEffects/perfectDetector.jl")

    export PerfectDetector, PerfectDetectorEventTable
    export bin_edges_from_centers, bin_widths_from_centers
    export oscillation_channel_table, interacting_events
    export plot_interacting_events

end
