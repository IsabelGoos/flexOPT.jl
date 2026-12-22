
function plot_energy_spectrum(reco_3d;
                              params  = neutrinoDetector.OrcaParameters(),
                              classes = 1:size(reco_3d, 3),
                              per_GeV = false)

    edges   = params.energy_edges_reco                    # from the config
    centers = sqrt.(edges[1:end-1] .* edges[2:end])       # geometric centres (log axis)
    widths  = diff(edges)

    fig = Figure(size = (450, 450))
    ax = Axis(fig[1, 1];
        xscale = log10,
        xlabel = "Reconstructed energy (GeV)",
        ylabel = per_GeV ? "Events / GeV" : "Events per bin",
        title  = "Reconstructed energy spectrum",
        xminorticksvisible = true,
        xminorticks = IntervalsBetween(9),
    )

    for k in classes
        counts = vec(sum(reco_3d[:, :, k]; dims = 2))     # sum over cosθ_reco
        per_GeV && (counts = counts ./ widths)
        stephist!(ax, centers; weights = counts, bins = edges,
                  linewidth = 2, label = params.class_names[k])
    end

    axislegend(ax; position = :rt)
    xlims!(ax, edges[1], edges[end])
    ylims!(ax; low = 0)
    return fig
end


function plot_cosθ_spectrum(reco_3d;
                            params  = neutrinoDetector.OrcaParameters(),
                            classes = 1:size(reco_3d, 3),
                            cosθ_range = (-1.0, 0.0))

    all_edges   = params.cosθ_edges_reco
    all_centers = (all_edges[1:end-1] .+ all_edges[2:end]) ./ 2

    sel     = cosθ_range[1] .<= all_centers .<= cosθ_range[2]   # bins to keep
    centers = all_centers[sel]
    first_i = findfirst(sel)
    edges   = all_edges[first_i : first_i + count(sel)]          # their edges (n + 1)

    fig = Figure(size = (450, 450))
    ax = Axis(fig[1, 1];
        xlabel = "Reconstructed cos(θ)",
        ylabel = "Events per bin",
        title  = "Reconstructed zenith-angle spectrum (up-going)",
    )

    for k in classes
        counts = vec(sum(reco_3d[:, sel, k]; dims = 1))          # sum over E_reco
        stephist!(ax, centers; weights = counts, bins = edges,
                  linewidth = 2, label = params.class_names[k])
    end

    axislegend(ax; position = :rb)
    xlims!(ax, edges[1], edges[end])
    ylims!(ax; low = 0)
    return fig
end