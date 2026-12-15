# Numerical functions shared by the annual Onyx tutorials and their benchmark.
module OnyxColumn

using Agate: Onyx
using Agate.Library.Allometry: AllometricParam, PowerLaw
using OceanBioME: Biogeochemistry, PrescribedPhotosyntheticallyActiveRadiation
using Oceananigans
using Oceananigans.Fields: FunctionField

const INITIAL_TRACERS = (; N=7.0, P_1=0.01, P_2=0.02, Z_1=0.03, Z_2=0.03, D=0.01)

@inline column_PAR(x, y, z, t) = 70.0 * exp(0.05z)

function make_column(bgc, grid)
    clock = Clock(; time=zero(grid))
    PAR = FunctionField{Center,Center,Center}(column_PAR, grid; clock)
    biology = Biogeochemistry(
        bgc; light_attenuation=PrescribedPhotosyntheticallyActiveRadiation(PAR)
    )
    model = HydrostaticFreeSurfaceModel(
        grid;
        clock,
        biogeochemistry=biology,
        closure=ScalarDiffusivity(; ν=1e-4, κ=1e-4),
        free_surface=Oceananigans.Models.ExplicitFreeSurface(),
    )
    set!(model; INITIAL_TRACERS...)
    return model
end

# Record both phytoplankton size classes at every time step, including the
# initial state.

function record_profiles!(profiles, model, settings)
    (; Δt, nsteps) = settings
    for i in 1:(nsteps + 1)
        for k in 1:model.grid.Nz
            profiles[i, k, 1] = model.tracers.P_1[1, 1, k]
            profiles[i, k, 2] = model.tracers.P_2[1, 1, k]
        end
        i <= nsteps && time_step!(model, Δt)
    end
    return nothing
end

function simulate_profiles!(profiles, input_values, model, parameter_map, settings)
    runtime = model.biogeochemistry.underlying_biogeochemistry
    copyto!(runtime.parameters.p, parameter_map(input_values))
    record_profiles!(profiles, model, settings)
    return nothing
end

function profiles_at_ratio(ratio, grid, sinking_speed, settings)
    bgc = Onyx.construct(;
        grid,
        sinking_tracers=(; D=sinking_speed),
        parameters=(; optimum_predator_prey_ratio=(; Z_1=ratio)),
    )
    profiles = zeros(settings.nsteps + 1, grid.Nz, 2)
    record_profiles!(profiles, make_column(bgc, grid), settings)
    return profiles
end

# The downward flux at 100 m uses the sinking detritus concentration in the
# cell immediately above the interface.

@inline export_flux(model, settings) =
    settings.sinking_speed * model.tracers.D[1, 1, settings.export_index]

function cumulative_export!(model, settings)
    (; Δt, nsteps, spinup_steps) = settings
    total = 0.0
    for step in 1:nsteps
        time_step!(model, Δt)
        if step > spinup_steps
            total += Δt * export_flux(model, settings)
        end
    end
    return total
end

function active_export!(runtime_values, model, settings)
    runtime = model.biogeochemistry.underlying_biogeochemistry
    copyto!(runtime.parameters.p, runtime_values)
    return cumulative_export!(model, settings)
end

function weighted_parameters(input_values, parameter_map, weights)
    return sum(parameter_map(input_values) .* weights)
end

function export_at_inputs(input_values, grid, settings)
    growth_prefactor, predation_prefactor, remineralization, ratio = input_values
    bgc = Onyx.construct(;
        grid,
        sinking_tracers=(; D=settings.sinking_speed),
        parameters=(;
            maximum_growth_rate=AllometricParam(
                PowerLaw(); prefactor=growth_prefactor, exponent=-0.15
            ),
            maximum_predation_rate=AllometricParam(
                PowerLaw(); prefactor=predation_prefactor, exponent=-0.16
            ),
            detritus_remineralization=remineralization,
            optimum_predator_prey_ratio=(; Z_1=ratio),
        ),
    )
    return cumulative_export!(make_column(bgc, grid), settings)
end

end # module
