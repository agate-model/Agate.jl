using Agate.Compilation: CompileContext, input_operand, process_parameter_operands
using Agate.Processes:
    ModelDefinition, Loss, ParticleScavenging, StateAdjustment, FreeMetalCap
using Agate.Runtime: apply_adjustment!
using Agate.Parameters: Parameter
using Agate.Components: component_tracers
using Agate.Diagnostics: Tendency

mutable struct ExtensionTransferRate <: Agate.Processes.AbstractFormulation
    calls::Int
end

struct ExtensionTransfer <: Agate.Processes.AbstractProcess
    source::Symbol
    destination::Symbol
    bindings::NamedTuple
    law::ExtensionTransferRate
end

function ExtensionTransfer(source::Symbol, destination::Symbol; bindings::NamedTuple)
    return ExtensionTransfer(source, destination, bindings, ExtensionTransferRate(0))
end

Agate.Processes.formulation(process::ExtensionTransfer) = process.law
Agate.Processes.authored_parameter_bindings(process::ExtensionTransfer) = process.bindings
function Agate.Processes.parameter_requirements(::ExtensionTransferRate)
    return (Agate.Processes.ParameterRequirement(:rate; domain=:positive),)
end
function Agate.Processes.participants(process::ExtensionTransfer)
    return (source=(process.source,), destination=(process.destination,))
end
function Agate.Processes.process_facts(process::ExtensionTransfer, ::Symbol, ::NamedTuple)
    return (; source=process.source, destination=process.destination)
end
function Agate.Processes.process_rate(law::ExtensionTransferRate, source, rate)
    law.calls += 1
    return source * rate
end
Agate.Processes.specific_rate_roles(::ExtensionTransferRate) = (:source,)
function Agate.Processes.process_specific_rate(
    ::ExtensionTransferRate, ::Val{:source}, source, rate
)
    return rate
end

function Agate.Compilation.process_rate_specs(
    named::Agate.Processes.CanonicalProcess{P}, context::CompileContext
) where {P<:ExtensionTransfer}
    source = only(component_tracers(context.layout, named.semantic_facts.source))
    destination = if Agate.Processes.process_id(named) === :invalid_transfer
        :not_a_realized_tracer
    else
        only(component_tracers(context.layout, named.semantic_facts.destination))
    end
    parameter_operands = process_parameter_operands(named, context)
    rate = Agate.Compilation.RateOp(
        Agate.Processes.formulation(named),
        (input_operand(context.layout, source), parameter_operands.rate),
    )
    routes = (
        source => Agate.Compilation.Weight{-1}(),
        destination => Agate.Compilation.Weight{1}(),
    )
    spec = Agate.Compilation.RateSpec(rate, (; source, destination), routes)
    # Identical independent events must both contribute to the tracer equations.
    return if Agate.Processes.process_id(named) === :duplicate_transfer
        (spec, spec)
    else
        (spec,)
    end
end

@testset "Custom process extension" begin
    components = (
        source=Agate.Components.Pool(:carbon), sink=Agate.Components.Pool(:carbon)
    )
    parameter_definitions = (transfer_rate=Parameter(0.5),)
    transfer = ExtensionTransfer(:source, :sink; bindings=(rate=:transfer_rate,))

    definition = ModelDefinition(;
        components, processes=(transfer=transfer,), parameter_definitions
    )
    bgc = Agate.Construction.construct(definition)
    state = (sink=1.0, source=2.0)
    test_tendencies(bgc, state, (source=-1.0, sink=1.0); rtol=0)
    events = Agate.Introspection.realized_rate_records(bgc, ExtensionTransfer)
    @test only(events).rate(bgc, model_inputs(bgc, state)) == 1.0
    # Preserve both events within one process and across separately named processes.
    decay = Agate.Processes.Remineralization(
        Agate.Processes.Linear();
        sources=:source,
        destination=:sink,
        bindings=(rate=(source=:transfer_rate,),),
    )
    for (processes, kind) in (
        ((duplicate_transfer=transfer,), ExtensionTransfer),
        ((first=decay, second=decay), Agate.Processes.Remineralization),
    )
        duplicate = Agate.Construction.construct(
            ModelDefinition(; components, processes, parameter_definitions)
        )
        records = Agate.Introspection.realized_rate_records(duplicate)
        @test length(records) == 2
        @test length(Agate.Introspection.realized_rate_records(duplicate, kind)) == 2
        @test Set(record.process for record in records) == Set(keys(processes))
        test_tendencies(duplicate, state, (source=-2.0, sink=2.0); rtol=0)
        @test diagnostic_at(duplicate, state, Tendency) ==
            (Tendency_source=-2.0, Tendency_sink=2.0)

        problem = Agate.Runtime.ode_problem(duplicate, state, 1.0)
        transfer.law.calls = 0
        @test initial_rhs(problem) == [-2.0, 2.0]
        if kind === ExtensionTransfer
            # Each independent event feeds both tracers with one evaluation.
            @test transfer.law.calls == 2
        end
    end
    @test diagnostic_at(bgc, state, ExtensionTransfer) ==
        (ExtensionTransfer_source=-1.0, ExtensionTransfer_sink=1.0)
    @test diagnostic_at(
        bgc, (source=0.0, sink=1.0), :transfer; tracer=:source, specific=true
    ) == (transfer_source_specific=-0.5,)
    @test_throws ArgumentError Agate.Construction.construct(
        definition; parameter_overrides=(transfer_rate=0.0,)
    )

    invalid_definition = ModelDefinition(;
        components, processes=(invalid_transfer=transfer,), parameter_definitions
    )
    message = argument_error_message(() -> Agate.Construction.construct(invalid_definition))
    @test occursin(":not_a_realized_tracer", message)
end

# An external mortality law shares the built-in conservative routing and analytic diagnostics.
struct SaturatingMortality <: Agate.Processes.AbstractFormulation end
function Agate.Processes.parameter_requirements(::SaturatingMortality)
    return (
        Agate.Processes.ParameterRequirement(
            :rate, (:plankton,); qualify=:plankton, domain=:nonnegative
        ),
        Agate.Processes.ParameterRequirement(
            :half, (:plankton,); qualify=:plankton, domain=:positive
        ),
    )
end
function Agate.Processes.process_rate(
    ::SaturatingMortality, inventory, reference, rate, half
)
    return rate * inventory * reference / (half + reference)
end
Agate.Processes.specific_rate_roles(::SaturatingMortality) = (:inventory,)
function Agate.Processes.process_specific_rate(
    ::SaturatingMortality, ::Val{:inventory}, inventory, reference, rate, half
)
    return rate * reference / (half + reference)
end

@testset "External mortality formulation" begin
    components = (P=nitrogen_plankton([1.0]), D=Agate.Components.Pool(:nitrogen))
    process = Agate.Processes.Mortality(
        SaturatingMortality(); plankton=:P, products=Agate.Processes.Products(:D)
    )
    definition = ModelDefinition(;
        components,
        processes=(mortality=process,),
        parameter_definitions=(rate=Parameter(0.2), half=Parameter(0.5)),
    )
    bgc = Agate.Construction.construct(definition)
    state = (P_1=2.0, D=0.0)
    test_tendencies(bgc, state, (P_1=-0.32, D=0.32))
    @test only(
        values(
            diagnostic_at(
                bgc, state, Agate.Diagnostics.MortalityLoss; tracer=:P_1, specific=true
            ),
        ),
    ) ≈ 0.16
    test_tendencies(bgc, (P_1=0.0, D=0.0), (P_1=0.0, D=0.0))
    @test_throws ArgumentError Agate.Construction.construct(
        definition; parameter_overrides=(half=0.0,)
    )
end

struct BoundedMortality <: Agate.Processes.AbstractFormulation end
function Agate.Processes.parameter_requirements(::BoundedMortality)
    return map((:lower, :upper)) do name
        return Agate.Processes.ParameterRequirement(
            name, (:plankton,); qualify=:plankton, domain=:nonnegative
        )
    end
end
Agate.Processes.parameter_order_constraints(::BoundedMortality) = (:lower => :upper,)
function Agate.Processes.process_rate(
    ::BoundedMortality, inventory, reference, lower, upper
)
    return inventory * (lower + upper * reference) / (1 + reference)
end

@testset "Mortality bounds by plankton and size class" begin
    # Author bindings in reverse order to distinguish lookup from rate argument order.
    mortality = Agate.Processes.Mortality(
        BoundedMortality();
        plankton=(:P, :Z),
        bindings=(upper=(Z=:z_max, P=:p_max), lower=(Z=:z_min, P=:p_min)),
    )
    definition = ModelDefinition(;
        components=(P=nitrogen_plankton([1.0]), Z=nitrogen_plankton([2.0, 3.0])),
        processes=(; mortality),
        parameter_definitions=(
            p_min=Parameter(0.25),
            p_max=Parameter(0.75),
            z_min=Parameter([0.5, 1.0]),
            z_max=Parameter([1.0, 3.0]),
        ),
    )
    bgc = Agate.Construction.construct(definition)
    test_tendencies(bgc, (P_1=3.0, Z_1=1.0, Z_2=3.0), (P_1=-1.875, Z_1=-0.75, Z_2=-7.5))
    test_construction_error(
        definition, ":Z_2", ":z_max", ":z_min"; parameter_overrides=(z_max=(Z_2=0.5,),)
    )
end

@testset "Growth product routing" begin
    components = (
        N=Agate.Components.Pool(:nitrogen),
        DOM=Agate.Components.Pool(:nitrogen),
        NH4=Agate.Components.Pool(:nitrogen),
        P=nitrogen_plankton([1.0]),
    )
    process = Agate.Processes.Growth(;
        plankton=:P,
        reference_resource=:N,
        bindings=(maximum_rate=:mu, product_fraction=:exudation),
        products=Agate.Processes.Products(
            (dissolved=:DOM, inorganic=:NH4); fractions=(inorganic=:share,)
        ),
    )
    parameter_definitions = (
        mu=Parameter(2.0), exudation=Parameter(0.2), share=Parameter(0.75)
    )
    bgc = Agate.Construction.construct(
        ModelDefinition(; components, processes=(growth=process,), parameter_definitions)
    )
    test_tendencies(
        bgc, (N=10.0, DOM=0.0, NH4=0.0, P_1=3.0), (N=-6.0, P_1=4.8, NH4=0.9, DOM=0.3)
    )
end

struct RestoreMinimum <: Agate.Processes.AbstractFormulation end

function Agate.Processes.parameter_requirements(::RestoreMinimum)
    return (Agate.Processes.ParameterRequirement(:minimum; domain=:nonnegative),)
end
Agate.Processes.adjusted_value(::RestoreMinimum, current, minimum) = max(current, minimum)

@testset "Explicit pool adjustments" begin
    components = (
        metal=Agate.Components.Pool(:iron), particles=Agate.Components.Pool(:carbon)
    )
    binding = (
        ligand_concentration=:ligand,
        stability_constant=:stability,
        maximum_free_concentration=:limit,
    )
    processes = (
        removal=Loss(
            ParticleScavenging(); source=:metal, particles=:particles, bindings=binding
        ),
        cap=StateAdjustment(FreeMetalCap(); target=:metal, bindings=binding),
        restore=StateAdjustment(RestoreMinimum(); target=:particles),
    )
    parameter_definitions = (
        rate=Parameter(0.5),
        exponent=Parameter(0.5),
        ligand=Parameter(2.0),
        stability=Parameter(1.0),
        limit=Parameter(0.5),
        minimum=Parameter(4.0),
    )
    definition = ModelDefinition(; components, processes, parameter_definitions)
    model = Agate.Construction.construct(definition)
    @test only(Agate.Introspection.realized_rate_records(model)).process == :removal
    initial = (metal=2.0, particles=1.0)
    query = (tracer=:metal, specific=true)
    @test only(diagnostic_at(model, initial, :removal; query...)) == -0.125
    problem = Agate.Runtime.ode_problem(model, initial, 1.0)
    state = copy(problem.u0)
    tendency = similar(state)
    for _ in 1:2
        problem.f(tendency, state, problem.p, 0.0)
        @test tendency == [-0.25, 0.0]
        @test state == problem.u0
    end

    # One unit was bound before the first cap. A second call re-equilibrates.
    push!(state, 7.0) # trailing diagnostic integral
    @test apply_adjustment!(state, model, :cap) == -0.5
    @test apply_adjustment!(state, model, :restore) == 3.0
    @test state == [1.5, 4.0, 7.0]
    @test apply_adjustment!(state, model, :cap) < 0

    active = Agate.Runtime.active_parameters(model; limit=true)
    current = Agate.Runtime.parameterized(model, [1.0]; active_parameters=active)
    @test iszero(apply_adjustment!(copy(problem.u0), current, :cap))
    unbound = Agate.Construction.construct(
        definition; parameter_overrides=(limit=0.0, ligand=0.0, stability=17.0)
    )
    @test all(iszero, model_tendencies(unbound, initial))
    @test iszero(
        only(diagnostic_at(unbound, (metal=0.0, particles=1.0), :removal; query...))
    )
    dilute = [0.0001, 1.0]
    apply_adjustment!(dilute, unbound, :cap)
    @test iszero(dilute[1])
    @test_throws ArgumentError apply_adjustment!(state, model, :removal)
    @test_throws DimensionMismatch apply_adjustment!([1.0], model, :restore)
end
