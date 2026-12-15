# Nutrient–plankton (NP) model with one nitrogen pool and one plankton size class.
function np_growth_definition(
    rate; nutrient_tracer=:N, diameter=2.0, factors=(;), factor_parameters=(;)
)
    return Agate.ModelDefinition(;
        components=(;
            nutrient_tracer => Agate.Components.Pool(:nitrogen),
            P=Agate.Components.Plankton(;
                states=(nitrogen=:nitrogen,),
                reference_state=:nitrogen,
                size_structure=[diameter],
            ),
        ),
        processes=(
            growth=Agate.Processes.Growth(;
                plankton=:P,
                reference_resource=nutrient_tracer,
                factors,
                bindings=(maximum_rate=:maximum_growth_rate,),
            ),
        ),
        parameter_definitions=(;
            maximum_growth_rate=Agate.Parameters.Parameter(rate), factor_parameters...
        ),
    )
end

function set_growth_rates!(model, rates)
    biology = model.biogeochemistry
    runtime = if hasproperty(biology, :underlying_biogeochemistry)
        biology.underlying_biogeochemistry
    else
        biology
    end
    copyto!(runtime.parameters.p, rates)
    return nothing
end
