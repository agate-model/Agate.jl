"""Small test-only helpers shared across the behavioral suite."""

using Agate
import OceanBioME
import Oceananigans.Architectures: architecture, CPU

using Agate.Library.Allometry: AllometricParam, ConstantParam, PowerLaw
using Oceananigans.Units: day

const PROCESS_COMPILER_RTOL = 1e-12
function process_compiler_isapprox(x, y)
    return isapprox(x, y; rtol=PROCESS_COMPILER_RTOL, atol=10eps(max(abs(x), abs(y))))
end

function diagnostic_at(bgc, state, selector; auxiliary=(;), kwargs...)
    rates = Agate.Diagnostics.biogeochemical_diagnostics(bgc, selector; kwargs...)
    return rates(bgc, state; auxiliary)
end

struct DummyGrid{T,Arch}
    arch::Arch
end

Base.eltype(::DummyGrid{T,Arch}) where {T,Arch} = T
architecture(g::DummyGrid) = g.arch

dummy_grid(::Type{T}; arch=CPU()) where {T<:AbstractFloat} = DummyGrid{T,typeof(arch)}(arch)

function argument_error_message(f)
    error = try
        f()
        nothing
    catch caught
        caught
    end
    @test error isa ArgumentError
    return error isa Exception ? sprint(showerror, error) : ""
end

function canonicalization_error_message(definition)
    return argument_error_message(() -> Agate.Processes.canonicalize_model(definition))
end

# Shared quota-model fixture used by authoring, compilation, and AD tests.
function quota_components()
    return (
        DIC=Agate.Components.Pool(:carbon),
        DIN=Agate.Components.Pool(:nitrogen),
        PO4=Agate.Components.Pool(:phosphorus),
        P=Agate.Components.Plankton(;
            states=(carbon=:carbon, nitrogen=:nitrogen, phosphorus=:phosphorus),
            reference_state=:carbon,
            size_structure=[1.0, 2.0],
        ),
    )
end

function quota_response(state, minimum, maximum)
    return Agate.Processes.QuotaResponse(
        Agate.Processes.NormalizedDroop();
        variable_state=state,
        bindings=(minimum_quota=minimum, maximum_quota=maximum),
    )
end

function quota_uptake(state, resource, bindings; plankton=:P)
    return Agate.Processes.NutrientUptake(
        Agate.Processes.QuotaRegulatedMonod();
        plankton,
        target_state=state,
        resource=resource,
        bindings=bindings,
    )
end

function quota_processes()
    responses = (
        nitrogen=quota_response(
            :nitrogen, :minimum_nitrogen_quota, :maximum_nitrogen_quota
        ),
        phosphorus=quota_response(
            :phosphorus, :minimum_phosphorus_quota, :maximum_phosphorus_quota
        ),
    )
    growth = Agate.Processes.Growth(;
        plankton=:P,
        reference_resource=:DIC,
        bindings=(maximum_rate=:maximum_growth_rate,),
        factors=(
            light=Agate.Processes.Light(
                Agate.Processes.Smith();
                driver=:PAR,
                bindings=(alpha=:photosynthetic_slope,),
            ),
            nutrients=Agate.Processes.NutrientLimitation(
                Agate.Processes.Liebig(); responses=responses
            ),
        ),
    )
    nitrogen_uptake = quota_uptake(
        :nitrogen,
        :DIN,
        (
            maximum_rate=:maximum_nitrogen_uptake,
            half_saturation=:nitrogen_half_saturation,
            minimum_quota=:minimum_nitrogen_quota,
            maximum_quota=:maximum_nitrogen_quota,
            hill=:nitrogen_uptake_hill,
        ),
    )
    phosphorus_uptake = quota_uptake(
        :phosphorus,
        :PO4,
        (
            maximum_rate=:maximum_phosphorus_uptake,
            half_saturation=:phosphorus_half_saturation,
            minimum_quota=:minimum_phosphorus_quota,
            maximum_quota=:maximum_phosphorus_quota,
            hill=:phosphorus_uptake_hill,
        ),
    )
    return (; growth, nitrogen_uptake, phosphorus_uptake)
end

function quota_parameters()
    return (
        maximum_growth_rate=Agate.Parameters.Parameter(0.5),
        photosynthetic_slope=Agate.Parameters.Parameter(0.05),
        minimum_nitrogen_quota=Agate.Parameters.Parameter(0.05),
        maximum_nitrogen_quota=Agate.Parameters.Parameter(0.2),
        minimum_phosphorus_quota=Agate.Parameters.Parameter(0.005),
        maximum_phosphorus_quota=Agate.Parameters.Parameter(0.02),
        maximum_nitrogen_uptake=Agate.Parameters.Parameter(0.1),
        nitrogen_half_saturation=Agate.Parameters.Parameter(0.2),
        nitrogen_uptake_hill=Agate.Parameters.Parameter(2.0),
        maximum_phosphorus_uptake=Agate.Parameters.Parameter(0.01),
        phosphorus_half_saturation=Agate.Parameters.Parameter(0.02),
        phosphorus_uptake_hill=Agate.Parameters.Parameter(2.0),
    )
end

function quota_definition()
    return Agate.Processes.ModelDefinition(;
        components=quota_components(),
        processes=quota_processes(),
        parameter_definitions=quota_parameters(),
    )
end

function quota_runtime_args(;
    DIC=10.0,
    DIN=1.0,
    PO4=1.0,
    P_1_carbon=1.0,
    P_1_nitrogen=0.1,
    P_1_phosphorus=0.01,
    P_2_carbon=0.0,
    P_2_nitrogen=0.0,
    P_2_phosphorus=0.0,
    PAR=100.0,
)
    return (
        0,
        0,
        0,
        0,
        DIC,
        DIN,
        PO4,
        P_1_carbon,
        P_1_nitrogen,
        P_1_phosphorus,
        P_2_carbon,
        P_2_nitrogen,
        P_2_phosphorus,
        PAR,
    )
end

function direct_npz_definition()
    C, P, Params = Agate.Components, Agate.Processes, Agate.Parameters
    components = (
        N=C.Pool(:nitrogen),
        P=C.Plankton(;
            states=(nitrogen=:nitrogen,), reference_state=:nitrogen, size_structure=[1.0]
        ),
        Z=C.Plankton(;
            states=(nitrogen=:nitrogen,), reference_state=:nitrogen, size_structure=[10.0]
        ),
    )
    processes = (
        growth_P=P.Growth(;
            plankton=:P,
            reference_resource=:N,
            bindings=(maximum_rate=:maximum_growth_rate,),
            factors=(
                light=P.Light(P.Smith(); driver=:PAR),
                nutrients=P.NutrientResponse(
                    P.Monod();
                    resource=:N,
                    bindings=(half_saturation=:nutrient_half_saturation,),
                ),
            ),
        ),
        grazing_Z_on_P=P.Consumption(
            P.PreferentialGrazing();
            consumers=:Z,
            resources=:P,
            bindings=(
                maximum_rate=:maximum_predation_rate,
                half_saturation=:holling_half_saturation,
                palatability=:palatability_matrix,
                assimilation=:assimilation_matrix,
            ),
            unassimilated_products=:N,
        ),
    )
    parameter_definitions = (
        maximum_growth_rate=Params.Parameter(Params.ConstantDefault(2e-5)),
        alpha=Params.Parameter(Params.ConstantDefault(2e-6)),
        nutrient_half_saturation=Params.Parameter(Params.ConstantDefault(0.2)),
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
    return Agate.ModelDefinition(; components, processes, parameter_definitions)
end

# Small process-defined model for Agate runtime and AD behavior tests.
# It intentionally uses Agate's direct-construction API, not a provider package.
function runtime_npz_definition()
    base = direct_npz_definition()
    nitrogen_plankton(diameters) = Agate.Components.Plankton(;
        states=(nitrogen=:nitrogen,),
        reference_state=:nitrogen,
        size_structure=diameters,
    )
    components = (
        N=base.components.N,
        D=Agate.Components.Pool(:nitrogen),
        P=nitrogen_plankton([2.0, 10.0]),
        Z=nitrogen_plankton([20.0, 100.0]),
    )
    remineralization = Agate.Processes.Remineralization(
        Agate.Processes.LinearRemineralization();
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

function runtime_npz_model(;
    plankton_pfts=nothing,
    parameters=(;),
    grid=nothing,
    scalar_type=nothing,
    sinking_tracers=nothing,
    open_bottom=true,
)
    return Agate.Construction.construct(
        runtime_npz_definition();
        plankton_pfts,
        parameter_overrides=parameters,
        grid,
        scalar_type,
        sinking_tracers,
        open_bottom,
    )
end

function runtime_npz_named_pfts()
    return (
        P=(diat=[2.0, 5.0, 10.0], dino=[8.0, 20.0]),
        Z=(microzoo=[30.0, 60.0], mesozoo=[100.0]),
    )
end

function runtime_npz_test_state(::Type{T}=Float64) where {T<:AbstractFloat}
    return (; N=T(7), D=T(1), P_1=T(0.01), P_2=T(0.01), Z_1=T(0.05), Z_2=T(0.05))
end

function runtime_npz_u0(::Type{T}=Float64) where {T<:AbstractFloat}
    return collect(values(runtime_npz_test_state(T)))
end

function runtime_npz_args(::Type{T}=Float64; PAR=100) where {T<:AbstractFloat}
    return (0, 0, 0, 0, values(runtime_npz_test_state(T))..., T(PAR))
end

function runtime_npz_growth_fixture(; mu=0.7 / day, kwargs...)
    return runtime_npz_model(;
        parameters=(maximum_growth_rate=(P_1=mu, P_2=mu),), kwargs...
    )
end

function test_tendencies(model, state::NamedTuple, expected::NamedTuple)
    names = Agate.Introspection.tracer_names(model)
    args = (0.0, 0.0, 0.0, 0.0, Tuple(getproperty(state, name) for name in names)...)
    for (tracer, tendency) in pairs(expected)
        @test model(Val(tracer), args...) ≈ tendency
    end
end

function model_tendencies(bgc, args; tracers=Tuple(Agate.Introspection.tracer_names(bgc)))
    return NamedTuple{tracers}(Tuple(bgc(Val(tracer), args...) for tracer in tracers))
end

# A model-family fixture defined entirely through Agate's public extension interface.
struct TestNPZFamily <: Agate.ModelFamilies.AbstractModelFamily end
Agate.Construction.family_id(::TestNPZFamily) = :TestNPZ
function Agate.ModelFamilies.component_definitions(::TestNPZFamily)
    return runtime_npz_definition().components
end
function Agate.ModelFamilies.process_definitions(::TestNPZFamily)
    return runtime_npz_definition().processes
end
function Agate.Parameters.parameter_definitions(::TestNPZFamily)
    return runtime_npz_definition().parameter_definitions
end

# A directly authored model exercises Agate's NPD adapter independently of providers.
function npd_test_definition()
    C = Agate.Components
    P = Agate.Processes
    components = (
        NO₃=C.Pool(:nitrogen),
        NH₄=C.Pool(:nitrogen),
        DOM=C.Pool(:nitrogen),
        solid_waste=C.Pool(:nitrogen),
        dissolved_waste=C.Pool(:nitrogen),
        inorganic_waste=C.Pool(:nitrogen),
        P=C.Plankton(;
            states=(nitrogen=:nitrogen,), reference_state=:nitrogen, size_structure=[1.0]
        ),
    )
    processes = (
        growth=P.Growth(;
            plankton=:P,
            reference_resource=:NO₃,
            bindings=(maximum_rate=:maximum_growth_rate,),
            factors=(
                light=P.Light(P.Smith(); driver=:PAR),
                temperature=P.Temperature(
                    P.Q10(:plankton);
                    driver=:T,
                    bindings=(
                        q10=:temperature_q10, reference_temperature=:reference_temperature
                    ),
                ),
            ),
        ),
        mortality=P.Mortality(
            P.LinearMortality();
            plankton=:P,
            bindings=(rate=:mortality_rate,),
            products=P.Products(
                (
                    solid=:solid_waste,
                    dissolved=:dissolved_waste,
                    inorganic=:inorganic_waste,
                );
                fractions=(dissolved=:dissolved_fraction, inorganic=:inorganic_fraction),
            ),
        ),
        remineralization=P.Remineralization(
            P.LinearRemineralization();
            sources=:DOM,
            destination=:NH₄,
            bindings=(rate=:remineralization_rate,),
        ),
    )
    parameter_definitions = (
        maximum_growth_rate=Agate.Parameters.Parameter(1.0),
        alpha=Agate.Parameters.Parameter(0.1),
        temperature_q10=Agate.Parameters.Parameter(2.0),
        reference_temperature=Agate.Parameters.Parameter(20.0),
        mortality_rate=Agate.Parameters.Parameter(0.2),
        dissolved_fraction=Agate.Parameters.Parameter(0.25),
        inorganic_fraction=Agate.Parameters.Parameter(0.125),
        remineralization_rate=Agate.Parameters.Parameter(0.4),
    )
    return Agate.ModelDefinition(; components, processes, parameter_definitions)
end

# The external provider contract is exercised without depending on a model package.
struct TestNPDFamily{Variant} <: Agate.ModelFamilies.AbstractModelFamily end
TestNPDFamily() = TestNPDFamily{:default}()
function Agate.ModelFamilies.select_variant(::TestNPDFamily, ::Val{:alternative})
    return TestNPDFamily{:alternative}()
end
Agate.Construction.family_id(::TestNPDFamily) = :TestNPD
function Agate.ModelFamilies.component_definitions(::TestNPDFamily)
    return npd_test_definition().components
end
Agate.ModelFamilies.process_definitions(::TestNPDFamily) = npd_test_definition().processes
function Agate.Parameters.parameter_definitions(::TestNPDFamily)
    return npd_test_definition().parameter_definitions
end
Agate.ModelFamilies.plankton_roles(::TestNPDFamily) = (phytoplankton=:P,)
function Agate.ModelFamilies.setting_definitions(::TestNPDFamily)
    return (
        chlorophyll_ratio=Agate.ModelFamilies.ModelSetting(1.31; domain=:nonnegative),
        carbon_ratio=Agate.ModelFamilies.ModelSetting(6.56; domain=:positive),
    )
end
function Agate.ModelFamilies.setting_definitions(::TestNPDFamily{:alternative})
    return (
        chlorophyll_ratio=Agate.ModelFamilies.ModelSetting(1.31; domain=:nonnegative),
        carbon_ratio=Agate.ModelFamilies.ModelSetting(7.0; domain=:positive),
    )
end
function Agate.Integrations.npd_configuration(::TestNPDFamily, _)
    return (nutrient_tracers=(:NO₃, :NH₄), consumed_detritus=(:DOM,), dependencies=(:T,))
end
