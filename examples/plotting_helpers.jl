# # [Plotting example results](@id plotting_helpers)

# These helpers were written for Agate's documentation examples. They use
# Oceananigans to read saved tracer concentrations and CairoMakie to plot them.
# To reuse them in your own Julia environment, install the required packages:
#
# ```julia
# using Pkg
# Pkg.add(["Agate", "Oceananigans", "CairoMakie"])
# ```
#
# With a version of Agate that includes this example file, load the helpers using:
#
# ```julia
# using Agate
# using CairoMakie
#
# include(pkgdir(Agate, "examples", "plotting_helpers.jl"))
# using .AgateExamplePlots: load_box_timeseries, plot_tracer_timeseries, plot_tracer_depth_time
# ```
#
# `load_box_timeseries` returns the output times and a named collection of tracer
# concentrations. Pass that collection to `plot_tracer_timeseries` to plot one
# simulation. To compare simulations, pass labelled series such as
# `["default" => default_series, "modified" => modified_series]`.
# Times passed to the plotting functions are in days.
#
# For a 1D column, pass its grid and a named tuple of cell-centred fields,
# with each matrix arranged as time × depth. The helper obtains depth
# coordinates from the grid and plots one panel per field.
#
# ```julia
# plot_tracer_depth_time(times, grid, concentrations)
# ```
#
# Signed fields can use a diverging colour map and a common symmetric
# colour range centred on zero:
#
# ```julia
# plot_tracer_depth_time(times, grid, sensitivities; colormap=:balance, symmetric=true)
# ```

module AgateExamplePlots

using Oceananigans: FieldTimeSeries, Center, znodes
using CairoMakie: Figure, Axis, Label, lines!, axislegend, heatmap!, Colorbar

export load_box_timeseries, plot_tracer_timeseries, plot_tracer_depth_time

function load_box_timeseries(filename, tracers)
    series = (;
        (
            tracer => FieldTimeSeries(filename, string(tracer))[1, 1, 1, :] for
            tracer in tracers
        )...
    )
    times = FieldTimeSeries(filename, string(first(tracers))).times
    return times, series
end

# A NamedTuple plots one simulation; a vector of `name => NamedTuple` pairs
# compares multiple simulations with the same tracer names.
function plot_tracer_timeseries(
    times,
    data;
    tracers=nothing,
    size=nothing,
    fontsize=14,
    columns=2,
    linewidth=2,
    title="",
    titles=nothing,
    ylabel="Concentration (mmol N / m³)",
    linestyles=(),
    legend=:first,
    legend_position=:rt,
)
    single = data isa NamedTuple
    runs = single ? ["" => data] : data
    isempty(runs) && throw(ArgumentError("At least one simulation is required"))
    tracer_names = isnothing(tracers) ? keys(last(first(runs))) : tracers
    figure_size = isnothing(size) ? (single ? (900, 600) : (900, 900)) : size
    fig = Figure(; size=figure_size, fontsize)
    if !isempty(title)
        Label(fig[0, 1:columns], title; fontsize=fontsize + 6)
    end

    for (i, tracer) in enumerate(tracer_names)
        row, col = divrem(i - 1, columns)
        ax = Axis(
            fig[row + 1, col + 1];
            xlabel="Time (days)",
            ylabel=single ? string(tracer) : ylabel,
            title=isnothing(titles) ? "$(tracer) concentration (mmol N / m³)" : titles[i],
        )
        for (j, (name, series)) in enumerate(runs)
            linestyle = j <= length(linestyles) ? linestyles[j] : :solid
            lines!(
                ax,
                times,
                getproperty(series, tracer);
                label=string(name),
                linewidth,
                linestyle,
            )
        end
        if !single && (legend == :all || (legend == :first && i == 1))
            axislegend(ax; position=legend_position)
        end
    end
    return fig
end

function plot_tracer_depth_time(
    times,
    grid,
    values;
    colormap=:viridis,
    symmetric=false,
    title="",
    colorbar_label="mmol N m⁻³",
)
    depths = znodes(grid, Center())
    fig = Figure(; size=(950, 100 + 250 * length(values)))
    if !isempty(title)
        Label(fig[0, 1:2], title; fontsize=18)
    end

    limits = if symmetric
        limit = max(maximum(field -> maximum(abs, field), values), eps(Float64))
        (; colorrange=(-limit, limit))
    else
        (;)
    end

    for (row, (name, field)) in enumerate(pairs(values))
        ax = Axis(fig[row, 1]; title=string(name), xlabel="Time (days)", ylabel="Depth (m)")
        heat = heatmap!(ax, times, depths, field; colormap, limits...)
        Colorbar(fig[row, 2], heat; label=colorbar_label)
    end
    return fig
end

end # module AgateExamplePlots
