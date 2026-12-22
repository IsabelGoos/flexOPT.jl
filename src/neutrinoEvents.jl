module neutrinoEvents

    using CairoMakie
    include("neutrinoEvents/generate_neutrino_events.jl")
    include("neutrinoEvents/plotting_tools.jl")
    export build_truth_vector

end
