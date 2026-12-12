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
  storage::MOI.Utilities.UniversalFallback{MOI.Utilities.Model{Float64}}
  # Typed constraint indices in evaluator row order.
  indices::Vector{MOI.ConstraintIndex{NonlinearFunction}}
  # ASL always evaluates the original objective, even when the solver changes sense.
  sense::MOI.OptimizationSense
end

function Model()
  return Model(
    MOI.Utilities.UniversalFallback(MOI.Utilities.Model{Float64}()),
    MOI.ConstraintIndex{NonlinearFunction}[],
    MOI.FEASIBILITY_SENSE,
  )
end

function MOI.Nonlinear.model(::Mode)
  return MOI.Nonlinear.ModelWithQuad(MOI.Nonlinear.ModelWithOracles(Model()))
end

MOI.supports_incremental_interface(::Model) = true
function MOI.is_empty(m::Model)
  return isempty(m.indices) &&
         m.sense == MOI.FEASIBILITY_SENSE &&
         isnothing(MOI.get(m, MOI.ObjectiveFunctionType()))
end

function MOI.empty!(m::Model)
  MOI.empty!(m.storage)
  empty!(m.indices)
  m.sense = MOI.FEASIBILITY_SENSE
  return
end

MOI.supports(::Model, ::Union{MOI.ObjectiveFunction{NonlinearFunction}, MOI.ObjectiveSense}) = true
function MOI.set(m::Model, ::MOI.ObjectiveSense, sense::MOI.OptimizationSense)
  m.sense = sense
  return
end
MOI.get(m::Model, ::MOI.ObjectiveSense) = m.sense
function MOI.get(m::Model, attr::MOI.ObjectiveFunctionType)
  return MOI.get(m.storage, attr) == NonlinearFunction ? NonlinearFunction : nothing
end
function MOI.get(m::Model, attr::MOI.ObjectiveFunction{NonlinearFunction})
  return MOI.get(m.storage, attr)
end
function MOI.set(m::Model, attr::MOI.ObjectiveFunction{NonlinearFunction}, f::NonlinearFunction)
  MOI.set(m.storage, MOI.ObjectiveSense(), MOI.MIN_SENSE)
  return MOI.set(m.storage, attr, f)
end
function MOI.Nonlinear.set_objective(m::Model, ::Nothing)
  return MOI.set(m.storage, MOI.ObjectiveSense(), MOI.FEASIBILITY_SENSE)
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
  ci = MOI.add_constraint(m.storage, f, s)
  push!(m.indices, ci)
  return typeof(ci)(length(m.indices))
end

function MOI.is_valid(m::Model, ci::MOI.ConstraintIndex{NonlinearFunction})
  return checkbounds(Bool, m.indices, ci.value) && m.indices[ci.value] isa typeof(ci)
end

function MOI.Utilities.rows(m::Model, ci::MOI.ConstraintIndex{NonlinearFunction})
  MOI.throw_if_not_valid(m, ci)
  return ci.value
end

function MOI.get(
  m::Model,
  attr::Union{MOI.ConstraintFunction, MOI.ConstraintSet, MOI.ConstraintDualStart},
  ci::MOI.ConstraintIndex{NonlinearFunction},
)
  return MOI.get(m.storage, attr, m.indices[MOI.Utilities.rows(m, ci)])
end

function MOI.set(
  m::Model,
  attr::Union{MOI.ConstraintSet, MOI.ConstraintDualStart},
  ci::MOI.ConstraintIndex{NonlinearFunction},
  value,
)
  return MOI.set(m.storage, attr, m.indices[MOI.Utilities.rows(m, ci)], value)
end

function MOI.get(
  m::Model,
  attr::Union{MOI.ListOfConstraintTypesPresent, MOI.NumberOfConstraints{NonlinearFunction}},
)
  return MOI.get(m.storage, attr)
end

function MOI.get(m::Model, ::MOI.ListOfConstraintIndices{NonlinearFunction, S}) where {S}
  CI = MOI.ConstraintIndex{NonlinearFunction, S}
  return [CI(i) for (i, ci) in enumerate(m.indices) if ci isa CI]
end

function MOI.Utilities.constraint_bounds(m::Model)
  bounds = MOI.Utilities.Hyperrectangle{Float64}()
  resize!(bounds, length(m.indices))
  for (i, ci) in enumerate(m.indices)
    MOI.Utilities.load_constants(bounds, i - 1, MOI.get(m.storage, MOI.ConstraintSet(), ci))
  end
  return bounds
end

MOI.supports(::Model, ::MOI.ConstraintDualStart, ::Type{<:MOI.ConstraintIndex{NonlinearFunction}}) =
  true

function MOI.Nonlinear.constraint_dual_starts(m::Model)
  return Union{Nothing, Float64}[
    MOI.get(m.storage, MOI.ConstraintDualStart(), ci) for ci in m.indices
  ]
end

include("evaluator.jl")

end
