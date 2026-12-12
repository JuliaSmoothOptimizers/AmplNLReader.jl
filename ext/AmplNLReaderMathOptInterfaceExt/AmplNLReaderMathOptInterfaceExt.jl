module AmplNLReaderMathOptInterfaceExt

import AmplNLReader
import MathOptInterface as MOI
import NLPModels

"""
    AmplNLReader.Mode()

Use the AMPL Solver Library to evaluate scalar nonlinear functions in a MathOptInterface
optimizer. Set `MOI.AutomaticDifferentiationBackend()` to `AmplNLReader.Mode()` before
adding variables or constraints. This constructor is available when MathOptInterface is loaded.
"""
struct Mode <: MOI.Nonlinear.AbstractAutomaticDifferentiation end

function __init__()
  setglobal!(AmplNLReader, :Mode, Mode)
  return
end

const NonlinearFunction = MOI.ScalarNonlinearFunction
const ScalarSet = Union{
  MOI.EqualTo{Float64},
  MOI.LessThan{Float64},
  MOI.GreaterThan{Float64},
  MOI.Interval{Float64},
}

mutable struct Model <: MOI.ModelLike
  sense::MOI.OptimizationSense
  objective::Union{Nothing, NonlinearFunction}
  constraints::Vector{Tuple{NonlinearFunction, ScalarSet}}
  dual_starts::Vector{Union{Nothing, Float64}}
end

Model() = Model(
  MOI.FEASIBILITY_SENSE,
  nothing,
  Tuple{NonlinearFunction, ScalarSet}[],
  Union{Nothing, Float64}[],
)

function MOI.Nonlinear.model(::Mode)
  return MOI.Nonlinear.ModelWithQuad(MOI.Nonlinear.ModelWithOracles(Model()))
end

MOI.supports_incremental_interface(::Model) = true
MOI.is_empty(m::Model) =
  isnothing(m.objective) && isempty(m.constraints) && m.sense == MOI.FEASIBILITY_SENSE

function MOI.empty!(m::Model)
  m.sense = MOI.FEASIBILITY_SENSE
  m.objective = nothing
  empty!(m.constraints)
  empty!(m.dual_starts)
  return
end

MOI.supports(::Model, ::Union{MOI.ObjectiveFunction{NonlinearFunction}, MOI.ObjectiveSense}) = true
function MOI.set(m::Model, ::MOI.ObjectiveSense, sense::MOI.OptimizationSense)
  m.sense = sense
  return
end
MOI.get(m::Model, ::MOI.ObjectiveSense) = m.sense
MOI.get(m::Model, ::MOI.ObjectiveFunctionType) =
  isnothing(m.objective) ? nothing : NonlinearFunction
MOI.get(m::Model, ::MOI.ObjectiveFunction{NonlinearFunction}) = copy(something(m.objective))
function MOI.set(m::Model, ::MOI.ObjectiveFunction{NonlinearFunction}, f::NonlinearFunction)
  m.objective = copy(f)
  return
end
function MOI.Nonlinear.set_objective(m::Model, ::Nothing)
  m.objective = nothing
  return
end

function MOI.get(::Model, ::MOI.ListOfSupportedNonlinearOperators)
  nl = MOI.FileFormats.NL
  return union(
    collect(keys(nl._JULIA_TO_AMPL)),
    keys(nl._UNARY_SPECIAL_CASES),
    keys(nl._BINARY_SPECIAL_CASES),
  )
end

MOI.supports_constraint(::Model, ::Type{NonlinearFunction}, ::Type{<:ScalarSet}) = true

function MOI.add_constraint(m::Model, f::NonlinearFunction, s::ScalarSet)
  push!(m.constraints, (copy(f), s))
  push!(m.dual_starts, nothing)
  return MOI.ConstraintIndex{NonlinearFunction, typeof(s)}(length(m.constraints))
end

function MOI.is_valid(m::Model, ci::MOI.ConstraintIndex{NonlinearFunction, S}) where {S}
  return checkbounds(Bool, m.constraints, ci.value) && m.constraints[ci.value][2] isa S
end

function MOI.Utilities.rows(m::Model, ci::MOI.ConstraintIndex{NonlinearFunction})
  MOI.throw_if_not_valid(m, ci)
  return ci.value
end

function MOI.get(m::Model, ::MOI.ConstraintFunction, ci::MOI.ConstraintIndex{NonlinearFunction})
  return copy(m.constraints[MOI.Utilities.rows(m, ci)][1])
end

function MOI.get(m::Model, ::MOI.ConstraintSet, ci::MOI.ConstraintIndex{NonlinearFunction})
  return m.constraints[MOI.Utilities.rows(m, ci)][2]
end

function MOI.set(
  m::Model,
  ::MOI.ConstraintSet,
  ci::MOI.ConstraintIndex{NonlinearFunction, S},
  set::S,
) where {S}
  i = MOI.Utilities.rows(m, ci)
  m.constraints[i] = (m.constraints[i][1], set)
  return
end

function MOI.get(m::Model, ::MOI.ListOfConstraintTypesPresent)
  return unique(Tuple{Type, Type}[(NonlinearFunction, typeof(s)) for (_, s) in m.constraints])
end

function MOI.get(m::Model, ::MOI.ListOfConstraintIndices{NonlinearFunction, S}) where {S}
  return [
    MOI.ConstraintIndex{NonlinearFunction, S}(i) for
    (i, (_, s)) in enumerate(m.constraints) if s isa S
  ]
end

function MOI.get(m::Model, ::MOI.NumberOfConstraints{NonlinearFunction, S}) where {S}
  return count(c -> c[2] isa S, m.constraints)
end

function MOI.Utilities.constraint_bounds(m::Model)
  bounds = [MOI.Interval(s) for (_, s) in m.constraints]
  return MOI.Utilities.Hyperrectangle([s.lower for s in bounds], [s.upper for s in bounds])
end

MOI.Nonlinear.constraint_dual_starts(m::Model) = m.dual_starts
MOI.supports(::Model, ::MOI.ConstraintDualStart, ::Type{<:MOI.ConstraintIndex{NonlinearFunction}}) =
  true

function MOI.get(m::Model, ::MOI.ConstraintDualStart, ci::MOI.ConstraintIndex{NonlinearFunction})
  return m.dual_starts[MOI.Utilities.rows(m, ci)]
end

function MOI.set(
  m::Model,
  ::MOI.ConstraintDualStart,
  ci::MOI.ConstraintIndex{NonlinearFunction},
  start,
)
  m.dual_starts[MOI.Utilities.rows(m, ci)] = start
  return
end

include("evaluator.jl")

end
