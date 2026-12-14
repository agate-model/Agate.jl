# Nitrogen transfer from one nutrient pool to a single plankton size class.
function spatial_growth_definition(rate)
    return Agate.ModelDefinition(;
        components=(
            N=Agate.Components.Pool(:nitrogen),
            P=Agate.Components.Plankton(;
                states=(nitrogen=:nitrogen,),
                reference_state=:nitrogen,
                size_structure=[2.0],
            ),
        ),
        processes=(
            growth=Agate.Processes.Growth(;
                plankton=:P,
                reference_resource=:N,
                bindings=(maximum_rate=:maximum_growth_rate,),
            ),
        ),
        parameter_definitions=(maximum_growth_rate=Agate.Parameters.Parameter(rate),),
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
