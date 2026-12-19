"""Small test-only helpers shared across the behavioral suite."""

using Agate
import OceanBioME
import Oceananigans.Architectures: architecture, CPU

using Agate.Library.Allometry: AllometricParam, ConstantParam, PowerLaw

include("plankton_models.jl")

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

function test_construction_error(definition, fragments...; kwargs...)
    @testset "Construction error identifying $(first(fragments))" begin
        message = argument_error_message(
            () -> Agate.Construction.construct(definition; kwargs...)
        )
        if !isempty(message)
            for fragment in fragments
                @test occursin(fragment, message)
            end
        end
    end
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

function initial_rhs(problem, p=problem.p)
    du = similar(problem.u0)
    problem.f(du, problem.u0, p, first(problem.tspan))
    return du
end

# Pack named values in the public calling order, independently of the test fixture.
function model_inputs(bgc, state::NamedTuple; auxiliary=(;))
    tracers = Tuple(Agate.Introspection.tracer_names(bgc))
    drivers = Tuple(Agate.Introspection.auxiliary_field_names(bgc))
    return (
        values(NamedTuple{tracers}(state))..., values(NamedTuple{drivers}(auxiliary))...
    )
end

function model_tendencies(bgc, args::Tuple)
    tracers = Tuple(Agate.Introspection.tracer_names(bgc))
    return NamedTuple{tracers}(Tuple(bgc(Val(tracer), args...) for tracer in tracers))
end

function model_tendencies(bgc, state::NamedTuple; auxiliary=(;))
    inputs = model_inputs(bgc, state; auxiliary)
    return model_tendencies(bgc, (0.0, 0.0, 0.0, 0.0, inputs...))
end

function test_tendencies(bgc, state, expected; auxiliary=(;), tolerances...)
    actual = model_tendencies(bgc, state; auxiliary)
    @testset "Tendency of $tracer" for (tracer, value) in pairs(expected)
        @test isapprox(actual[tracer], value; tolerances...)
    end
    return actual
end

# A model-family fixture defined entirely through Agate's public extension interface.
struct TestNPZFamily <: Agate.ModelFamilies.AbstractModelFamily end
Agate.Construction.family_id(::TestNPZFamily) = :TestNPZ
function Agate.ModelFamilies.component_definitions(::TestNPZFamily)
    return npzd_definition().components
end
function Agate.ModelFamilies.process_definitions(::TestNPZFamily)
    return npzd_definition().processes
end
function Agate.Parameters.parameter_definitions(::TestNPZFamily)
    return npzd_definition().parameter_definitions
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
        P=nitrogen_plankton([1.0]),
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
