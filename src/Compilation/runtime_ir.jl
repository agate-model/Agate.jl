"""Lean static runtime IR used by compiled process tendencies.

Leaf operands encode indices and parameter names in their types and therefore carry no fields.
Composite operands carry child nodes because their structure is assembled at setup time.
"""

"""Static operand that reads one pre-indexed tracer or auxiliary input."""
struct InputOp{Index} end

"""Static operand that reads one pre-indexed runtime parameter value."""
struct ParameterOp{Name,Indices} end

"""Static operand whose value is one minus the sum of child operands."""
struct ComplementOp{Operands}
    operands::Operands
end

"""Supply remaining after subtracting the product of the retained factors."""
struct ResidualOp{Supply,Retained}
    supply::Supply
    retained::Retained
end

"""Static operand that evaluates a tuple of child operands."""
struct TupleOp{Operands}
    operands::Operands
end

"""Static scalar reduction ``sum((value * weight)^Exponent)`` over paired operands.

The reduction stays inside the runtime IR instead of embedding a fully expanded tuple
reduction in every consumer-resource edge. This keeps generated consumption expressions
compact as the number of resources increases.
"""
struct ProductPowerSumOp{Exponent,Values,Weights}
    values::Values
    weights::Weights
end

function ProductPowerSumOp{Exponent}(values::Tuple, weights::Tuple) where {Exponent}
    return ProductPowerSumOp{Exponent,typeof(values),typeof(weights)}(values, weights)
end

"""Static operand that divides one child operand by another."""
struct QuotientOp{Numerator,Denominator}
    numerator::Numerator
    denominator::Denominator
end

@inline operand_value(::InputOp{Index}, bgc, args) where {Index} = @inbounds args[Index]
@inline operand_value(::ParameterOp{Name,()}, bgc, args) where {Name} =
    getproperty(bgc.parameters, Name)
@inline operand_value(::ParameterOp{Name,Indices}, bgc, args) where {Name,Indices} =
    parameter_at(getproperty(bgc.parameters, Name), Val(Indices))

@inline function _operand_sum(operands::Tuple{T1}, bgc, args) where {T1}
    return operand_value(first(operands), bgc, args)
end

@inline function _operand_sum(
    operands::Tuple{T1,T2,Vararg{Any,N}}, bgc, args
) where {T1,T2,N}
    return operand_value(first(operands), bgc, args) +
           _operand_sum(Base.tail(operands), bgc, args)
end

@inline function operand_value(op::ComplementOp, bgc, args)
    total = _operand_sum(op.operands, bgc, args)
    return one(total) - total
end
@inline operand_value(op::TupleOp, bgc, args) = operand_values(op.operands, bgc, args)

@inline _product_power(value, weight, ::Val{1}) = value * weight
@inline _product_power(value, weight, ::Val{Exponent}) where {Exponent} =
    (value * weight)^Exponent

@inline function _product_power_sum(
    values::Tuple{V}, weights::Tuple{W}, bgc, args, exponent
) where {V,W}
    return _product_power(
        operand_value(first(values), bgc, args),
        operand_value(first(weights), bgc, args),
        exponent,
    )
end

@inline function _product_power_sum(
    values::Tuple{V1,V2,Vararg{Any,N}},
    weights::Tuple{W1,W2,Vararg{Any,N}},
    bgc,
    args,
    exponent,
) where {V1,V2,W1,W2,N}
    current = _product_power(
        operand_value(first(values), bgc, args),
        operand_value(first(weights), bgc, args),
        exponent,
    )
    return current +
           _product_power_sum(Base.tail(values), Base.tail(weights), bgc, args, exponent)
end

@inline function operand_value(op::ProductPowerSumOp{Exponent}, bgc, args) where {Exponent}
    return _product_power_sum(op.values, op.weights, bgc, args, Val(Exponent))
end

@inline operand_value(op::QuotientOp, bgc, args) =
    operand_value(op.numerator, bgc, args) / operand_value(op.denominator, bgc, args)

@inline operand_values(::Tuple{}, bgc, args) = ()
@inline function operand_values(operands::Tuple, bgc, args)
    return (
        operand_value(first(operands), bgc, args),
        operand_values(Base.tail(operands), bgc, args)...,
    )
end

"""One multiplicative factor attached to a canonical process rate."""
struct FactorOp{Formulation,Operands}
    formulation::Formulation
    operands::Operands
end

@inline function (factor::FactorOp)(bgc, args)
    values = operand_values(factor.operands, bgc, args)
    return factor_value(factor.formulation, values...)
end

@inline operand_value(factor::FactorOp, bgc, args) = factor(bgc, args)

@inline apply_rate_factor(rate, value) = rate * value
@inline apply_rate_factors(::Tuple{}, bgc, args, rate) = rate
@inline function apply_rate_factors(factors::Tuple, bgc, args, rate)
    value = first(factors)(bgc, args)
    return apply_rate_factors(Base.tail(factors), bgc, args, apply_rate_factor(rate, value))
end

"""Canonical runtime process rate: formulation plus static operand tuple."""
struct RateOp{Formulation,Operands,Factors}
    formulation::Formulation
    operands::Operands
    factors::Factors
end

function RateOp(formulation, operands::Tuple; factors=())
    return RateOp{typeof(formulation),typeof(operands),typeof(factors)}(
        formulation, operands, factors
    )
end

# The switching exponent is fixed when the food web is compiled. Carry the law
# in the type instead of copying an integer into every grazing route on the GPU.
struct StaticGrazing{Formulation} end

function RateOp(
    formulation::PreferentialGrazing, @nospecialize(operands::Tuple); factors=()
)
    law = isbits(formulation) ? StaticGrazing{formulation}() : formulation
    return RateOp(law, operands, factors)
end

@inline function Base.getproperty(
    rate::RateOp{StaticGrazing{Formulation}}, name::Symbol
) where {Formulation}
    return name === :formulation ? Formulation : getfield(rate, name)
end

@inline function (rate::RateOp)(bgc, args)
    values = operand_values(rate.operands, bgc, args)
    return _rate_value(rate.formulation, rate.factors, bgc, args, values)
end

@inline function _rate_value(formulation, factors, bgc, args, values)
    value = process_rate(formulation, values...)
    return apply_rate_factors(factors, bgc, args, value)
end

"""Static multiplicative flux weight with sign encoded in the type."""
struct Weight{Sign,Operands}
    operands::Operands
end

Weight{Sign}(operands::Tuple=()) where {Sign} = Weight{Sign,typeof(operands)}(operands)

@inline function weight_product(operands::Tuple{T1}, bgc, args) where {T1}
    return operand_value(first(operands), bgc, args)
end

@inline function weight_product(
    operands::Tuple{T1,T2,Vararg{Any,N}}, bgc, args
) where {T1,T2,N}
    return operand_value(first(operands), bgc, args) *
           weight_product(Base.tail(operands), bgc, args)
end

@inline function operand_value(op::ResidualOp, bgc, args)
    return operand_value(op.supply, bgc, args) - weight_product(op.retained, bgc, args)
end

@inline apply_weight(::Weight{1,Tuple{}}, bgc, args, rate) = rate
@inline apply_weight(::Weight{-1,Tuple{}}, bgc, args, rate) = -rate
@inline apply_weight(weight::Weight{1}, bgc, args, rate) =
    weight_product(weight.operands, bgc, args) * rate
@inline apply_weight(weight::Weight{-1}, bgc, args, rate) =
    -weight_product(weight.operands, bgc, args) * rate

"""Lean runtime flux term containing only its scientific rate and weight."""
struct FluxTerm{Rate,FluxWeight}
    rate::Rate
    weight::FluxWeight
end

@inline function (term::FluxTerm)(bgc, args)
    rate = term.rate(bgc, args)
    return apply_weight(term.weight, bgc, args, rate)
end

struct StaticFluxEquation{Terms}
    terms::Terms
end

struct StaticZeroEquation end

@inline (::StaticZeroEquation)(bgc, args::Tuple) = zero(first(args))

@inline function _sum_fluxes(terms::Tuple{T1}, bgc, args) where {T1}
    return first(terms)(bgc, args)
end

@inline function _sum_fluxes(terms::Tuple{T1,T2,Vararg{Any,N}}, bgc, args) where {T1,T2,N}
    return first(terms)(bgc, args) + _sum_fluxes(Base.tail(terms), bgc, args)
end

@inline function (equation::StaticFluxEquation)(bgc, args::Tuple)
    return @inline _tracer_tendency(equation.terms, bgc, args)
end
