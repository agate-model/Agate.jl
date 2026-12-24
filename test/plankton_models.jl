using Oceananigans.Units: day

function nitrogen_plankton(diameters)
    return Agate.Components.Plankton(;
        states=(nitrogen=:nitrogen,), reference_state=:nitrogen, size_structure=diameters
    )
end

# Nutrient–plankton (NP) model with one nitrogen pool and one plankton size class.
function np_growth_definition(
    rate;
    nutrient_tracer=:N,
    diameter=2.0,
    factors=(;),
    rate_limit=nothing,
    products=nothing,
    factor_parameters=(;),
)
    return Agate.ModelDefinition(;
        components=(;
            nutrient_tracer => Agate.Components.Pool(:nitrogen),
            P=nitrogen_plankton([diameter]),
        ),
        processes=(
            growth=Agate.Processes.Growth(;
                plankton=:P,
                reference_resource=nutrient_tracer,
                factors,
                rate_limit,
                products,
                bindings=(maximum_rate=:maximum_growth_rate,),
            ),
        ),
        parameter_definitions=(;
            maximum_growth_rate=Agate.Parameters.Parameter(rate), factor_parameters...
        ),
    )
end

function direct_npz_definition()
    P, Params = Agate.Processes, Agate.Parameters
    np = np_growth_definition(
        2e-5;
        diameter=1.0,
        factors=(
            light=P.Light(P.Smith(); driver=:PAR),
            nutrients=P.NutrientResponse(
                P.Monod();
                resource=:N,
                bindings=(half_saturation=:nutrient_half_saturation,),
            ),
        ),
        factor_parameters=(
            alpha=Params.Parameter(2e-6), nutrient_half_saturation=Params.Parameter(0.2)
        ),
    )
    components = (; np.components..., Z=nitrogen_plankton([10.0]))
    grazing, parameters = npz_grazing(:N)
    return Agate.ModelDefinition(;
        components,
        processes=(growth_P=np.processes.growth, grazing_Z_on_P=grazing),
        parameter_definitions=merge(np.parameter_definitions, parameters),
    )
end

# The CPU and GPU fixtures use the same grazing law and derived interactions.
function npz_grazing(waste)
    P, Params = Agate.Processes, Agate.Parameters
    grazing = P.Consumption(
        P.PreferentialGrazing();
        consumers=:Z,
        resources=:P,
        bindings=(
            maximum_rate=:maximum_predation_rate,
            half_saturation=:holling_half_saturation,
            palatability=:palatability_matrix,
            assimilation=:assimilation_matrix,
        ),
        unassimilated_products=waste,
    )
    parameters = (
        maximum_predation_rate=Params.Parameter(Params.ConstantDefault(5e-5)),
        holling_half_saturation=Params.Parameter(Params.ConstantDefault(0.1)),
        optimum_predator_prey_ratio=Params.ConstructionParameter(
            Params.ConstantDefault(10.0); axes=:consumer
        ),
        specificity=Params.ConstructionParameter(
            Params.ConstantDefault(0.3); axes=:consumer
        ),
        protection=Params.ConstructionParameter(
            Params.ConstantDefault(0.0); axes=:resource
        ),
        assimilation_efficiency=Params.ConstructionParameter(
            Params.ConstantDefault(0.7); axes=:consumer
        ),
        palatability_matrix=Params.Parameter(
            Params.DerivedDefault(
                Params.AllometricPalatability();
                deps=(:optimum_predator_prey_ratio, :specificity, :protection),
            ),
        ),
        assimilation_matrix=Params.Parameter(
            Params.DerivedDefault(
                Params.BroadcastConsumerAcrossResources(); deps=(:assimilation_efficiency,)
            ),
        ),
    )
    return grazing, parameters
end

# Small process-defined model for Agate runtime and AD behavior tests.
# It intentionally uses Agate's direct-construction API, not a provider package.
function npzd_definition()
    base = direct_npz_definition()
    components = (
        N=base.components.N,
        D=Agate.Components.Pool(:nitrogen),
        P=nitrogen_plankton([2.0, 10.0]),
        Z=nitrogen_plankton([20.0, 100.0]),
    )
    remineralization = Agate.Processes.Remineralization(
        Agate.Processes.Linear();
        sources=:D,
        destination=:N,
        bindings=(rate=:detritus_remineralization,),
    )
    return Agate.ModelDefinition(;
        components,
        processes=merge(base.processes, (; remineralization)),
        parameter_definitions=merge(
            base.parameter_definitions,
            (detritus_remineralization=Agate.Parameters.Parameter(1e-5),),
        ),
    )
end

function npzd_model(;
    plankton_pfts=nothing,
    parameters=(;),
    grid=nothing,
    scalar_type=nothing,
    sinking_tracers=nothing,
    open_bottom=true,
)
    return Agate.Construction.construct(
        npzd_definition();
        plankton_pfts,
        parameter_overrides=parameters,
        grid,
        scalar_type,
        sinking_tracers,
        open_bottom,
    )
end

function npzd_named_pfts()
    return (
        P=(diat=[2.0, 5.0, 10.0], dino=[8.0, 20.0]),
        Z=(microzoo=[30.0, 60.0], mesozoo=[100.0]),
    )
end

function npzd_state(::Type{T}=Float64) where {T<:Real}
    return (; N=T(7), D=T(1), P_1=T(0.01), P_2=T(0.01), Z_1=T(0.05), Z_2=T(0.05))
end

function npzd_u0(::Type{T}=Float64) where {T<:AbstractFloat}
    return collect(values(npzd_state(T)))
end

function npzd_args(::Type{T}=Float64; PAR=100) where {T<:Real}
    return (0, 0, 0, 0, values(npzd_state(T))..., T(PAR))
end

function npzd_growth_fixture(; mu=0.7 / day, kwargs...)
    return npzd_model(; parameters=(maximum_growth_rate=(P_1=mu, P_2=mu),), kwargs...)
end

Base.@kwdef struct TestMortalityFamily{L,D} <: Agate.ModelFamilies.AbstractModelFamily
    law::L = Agate.Processes.Linear()
    destinations::D = (solid=:PON, dissolved=:DON)
end
Agate.Construction.family_id(::TestMortalityFamily) = :TestMortality

function Agate.ModelFamilies.component_definitions(::TestMortalityFamily)
    pool = Agate.Components.Pool(:nitrogen)
    return (PON=pool, DON=pool, P=nitrogen_plankton([1.0, 9.0]))
end

function Agate.ModelFamilies.process_definitions(family::TestMortalityFamily)
    P = Agate.Processes
    products = P.Products(
        family.destinations; fractions=(solid=:share,), fraction_axes=(solid=:plankton,)
    )
    return (mortality=P.Mortality(family.law; plankton=:P, products),)
end

function Agate.Parameters.parameter_definitions(::TestMortalityFamily)
    Params = Agate.Parameters
    return (rate=Params.Parameter([0.5, 1.0]), share=Params.Parameter(1.0))
end

mortality_state(p1=2.0, p2=3.0) = (PON=0.0, DON=0.0, P_1=p1, P_2=p2)
mortality_share(coeffs, diameter) = diameter / (diameter + coeffs.half_saturation)
mortality_law(k=3.0) = AllometricParam(mortality_share; half_saturation=k)
