module neutrinoFlux
    #  (c) Yael Deniz and Isabel Goos 2026

    using DataFrames, Interpolations
    using Downloads, CodecZlib, DelimitedFiles
    using CairoMakie, Statistics
    using ..commonBatchs: myProduceOrLoad
    include("neutrinoFlux/config.jl")
    include("neutrinoFlux/generate_neutrino_flux.jl")
    include("neutrinoFlux/plotting_tools.jl")
    export read_neutrino_flux_table, produce_neutrino_flux
    export produce_or_load_neutrino_flux
    export plot_neutrino_flux_spectra, plot_neutrino_flux_heatmap, plot_nuflux
    export set_default_neutrino_flux!
    export DEFAULT_NUFLUX_MODEL, DEFAULT_NUFLUX_PARAMS

end
