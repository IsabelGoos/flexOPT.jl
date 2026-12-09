using CairoMakie, Statistics

const LOGTICKS = (
    xticks = LogTicks(-20:20),
    yticks = LogTicks(-20:20),

    xminorticks = IntervalsBetween(9),
    yminorticks = IntervalsBetween(9),
    xminorticksvisible = true,
    yminorticksvisible = true,

    # major ticks: long, outward
    xticksize = 8,   yticksize = 8,
    xtickalign = 0,  ytickalign = 0,

    # minor ticks: short, outward
    xminorticksize = 4,   yminorticksize = 4,
    xminortickalign = 0,  yminortickalign = 0,

    xgridvisible = true,
    ygridvisible = true,
    xminorgridvisible = true,
    yminorgridvisible = true,
)
"""
    plot_nuflux(E, fluxes, errs; cosθ=nothing, cosθ0=nothing, axis_kwargs=(;), size=(1000, 450))

Plot E³Φ (left, in m⁻²) and Φ (right, in cm⁻²) versus energy, with 1σ bands.

# Arguments
- `E`: energies [GeV].
- `fluxes`, `errs`: `(νμ, ν̄μ, νe, ν̄e)`, each a matrix `(nE, nθ)` in m⁻² s⁻¹ sr⁻¹ GeV⁻¹.

# Keywords
- `cosθ`, `cosθ0`: if both are given, use the bin of `cosθ` closest to `cosθ0`
  instead of averaging over all directions.
- `axis_kwargs`: extra `Axis` settings applied to both panels (e.g. `logticks`).
"""
function plot_nuflux(E, fluxes, errs;
        cosθ = nothing, cosθ0 = nothing,
        axis_kwargs = LOGTICKS, size = (1000, 450))

    labels = [L"\nu_\mu", L"\bar\nu_\mu", L"\nu_e", L"\bar\nu_e"]
    colors = Makie.wong_colors()[1:4]

    # Pick a single direction or average over all of them.
    if isnothing(cosθ) || isnothing(cosθ0)
        pick = M -> vec(mean(M, dims = 2))
        title = "All-direction averaged flux"
    else
        i = argmin(abs.(cosθ .- cosθ0))
        pick = M -> M[:, i]
        title = "cosθ = $(round(cosθ[i], digits = 3))"
    end

    fig = Figure(size = size)

    ax1 = Axis(fig[1, 1]; xscale = log10, yscale = log10,
        xlabel = "E [GeV]",
        ylabel = L"E^3\,\Phi\ [\mathrm{GeV^{2}\,m^{-2}\,s^{-1}\,sr^{-1}}]",
        title, axis_kwargs...)
    ax2 = Axis(fig[1, 2]; xscale = log10, yscale = log10,
        xlabel = "E [GeV]",
        ylabel = L"\Phi\ [\mathrm{GeV^{-1}\,cm^{-2}\,s^{-1}\,sr^{-1}}]",
        title, axis_kwargs...)

    for (label, flux, err, c) in zip(labels, fluxes, errs, colors)
        φ, Δφ = pick(flux), pick(err)

        band!(ax1, E, E .^ 3 .* (φ .- Δφ), E .^ 3 .* (φ .+ Δφ); color = (c, 0.25))
        lines!(ax1, E, E .^ 3 .* φ; label, linewidth = 2, color = c)

        φc, Δφc = φ ./ 1e4, Δφ ./ 1e4          # m⁻² → cm⁻²
        band!(ax2, E, φc .- Δφc, φc .+ Δφc; color = (c, 0.25))
        lines!(ax2, E, φc; label, linewidth = 2, color = c)
    end

    axislegend(ax1; position = :cb)
    axislegend(ax2; position = :cb)
    return fig
end

# """
#     NeutrinoFluxTable

# Named-tuple flux table evaluated on the exact flexOPT binning. Every matrix has
# shape `(length(energies), length(cosθgrid))`, matching the first two dimensions
# of the oscillation-probability arrays.
# """
# const NeutrinoFluxTable = NamedTuple{
#     (:model, :energies, :cosθgrid, :νμ, :νe, :antiνμ, :antiνe, :uncertainties),
# }



# """
#     plot_neutrino_flux_spectra(table; energy_power=3, angular=:mean)

# Create a Makie figure of the four atmospheric-flux spectra. `angular` may be
# `:mean` or `:sum`; the former is independent of the number of angular bins.
# """
# function plot_neutrino_flux_spectra(
#     table::NeutrinoFluxTable;
#     energy_power::Real=3,
#     angular::Symbol=:mean,
# )
#     angular in (:mean, :sum) ||
#         throw(ArgumentError("angular must be :mean or :sum"))
#     reduce_angles = angular === :mean ?
#                     matrix -> vec(sum(matrix; dims=2)) ./ size(matrix, 2) :
#                     matrix -> vec(sum(matrix; dims=2))
#     figure = Figure()
#     axis = Axis(
#         figure[1, 1];
#         xscale=log10,
#         yscale=log10,
#         xlabel="E / GeV",
#         ylabel="ϕ E^$(energy_power)",
#     )
#     scale = table.energies .^ energy_power
#     for (field, label) in (
#         (:νe, "νₑ"),
#         (:νμ, "νμ"),
#         (:antiνe, "ν̄ₑ"),
#         (:antiνμ, "ν̄μ"),
#     )
#         lines!(
#             axis,
#             table.energies,
#             scale .* reduce_angles(getproperty(table, field));
#             label=label,
#         )
#     end
#     axislegend(axis; position=:lb)
#     return (; figure, axis)
# end





# """
#     plot_neutrino_flux_heatmap(table; flavor=:νμ, logscale=true)

# Create a Makie `(energy, cosθ)` heatmap for one flavor. The returned named
# tuple contains `figure`, `axis`, `plot` and `colorbar`.
# """
# function plot_neutrino_flux_heatmap(
#     table::NeutrinoFluxTable;
#     flavor::Symbol=:νμ,
#     logscale::Bool=true,
# )
#     values = _flux_component(table, flavor)
#     plotted = logscale ? log10.(max.(values, floatmin(Float64))) : values
#     figure = Figure()
#     axis = Axis(
#         figure[1, 1];
#         xlabel="log₁₀(E / GeV)",
#         ylabel="cosθ",
#         title=string(flavor),
#     )
#     heatmap_plot = heatmap!(
#         axis,
#         log10.(table.energies),
#         table.cosθgrid,
#         plotted,
#     )
#     colorbar = Colorbar(
#         figure[1, 2],
#         heatmap_plot;
#         label=logscale ? "log₁₀(ϕ)" : "ϕ",
#     )
#     return (; figure, axis, plot=heatmap_plot, colorbar)
# end




# function _flux_component(table::NeutrinoFluxTable, flavor::Symbol)
#     aliases = (
#         νe=:νe,
#         nue=:νe,
#         νμ=:νμ,
#         numu=:νμ,
#         antiνe=:antiνe,
#         antinue=:antiνe,
#         antiνμ=:antiνμ,
#         antinumu=:antiνμ,
#     )
#     hasproperty(aliases, flavor) ||
#         throw(ArgumentError(
#             "unknown flavor $flavor; use :νe, :νμ, :antiνe or :antiνμ",
#         ))
#     canonical = getproperty(aliases, flavor)
#     return getproperty(table, canonical)
# end







