# ModelWithQuad supplies the decision variables separately from the nonlinear functions.
struct NLSource <: MOI.ModelLike
  model::MOI.Utilities.Model{Float64}
  variables::Vector{MOI.VariableIndex}
end

MOI.get(src::NLSource, ::MOI.ListOfVariableIndices) = src.variables
MOI.get(src::NLSource, attr::MOI.AbstractModelAttribute) = MOI.get(src.model, attr)
function MOI.get(src::NLSource, attr::MOI.AbstractConstraintAttribute, ci::MOI.ConstraintIndex)
  return MOI.get(src.model, attr, ci)
end

mutable struct Evaluator <: MOI.AbstractNLPEvaluator
  model::Model
  variables::Vector{MOI.VariableIndex}
  nlp::AmplNLReader.AmplModel
  # Each entry gives the corresponding MOI position of an NL column or row.
  columns::Vector{Int}
  rows::Vector{Int}

  Evaluator(m, vars) = new(m, vars)
end

function MOI.Nonlinear.Evaluator(m::Model, ::Mode, vars::Vector{MOI.VariableIndex})
  return Evaluator(m, vars)
end

MOI.features_available(::Evaluator) = [:Grad, :Jac, :Hess, :JacVec, :HessVec]

function MOI.initialize(d::Evaluator, features::Vector{Symbol})
  # ASL exits the process if the NL header declares zero variables.
  if isempty(d.variables)
    throw(ArgumentError("ASL requires at least one decision variable."))
  end
  for feature in features
    if !(feature in MOI.features_available(d))
      error("Unsupported feature: $feature")
    end
  end
  src = NLSource(d.model.storage.model, d.variables)
  nl = MOI.FileFormats.NL.Model()
  index_map = MOI.copy_to(nl, src)
  # copy_to maps variable indices, but the file groups columns by nonlinear use.
  positions = Dict(index_map[v] => i for (i, v) in enumerate(d.variables))
  columns = [positions[v] for v in nl.order]
  rows = invperm([index_map[ci].value for ci in d.model.indices])
  nlp = mktempdir() do directory
    path = joinpath(directory, "model.nl")
    MOI.write_to_file(nl, path)
    return AmplNLReader.AmplModel(path; safe = true)
  end
  d.nlp, d.columns, d.rows = nlp, columns, rows
  return
end

# The file always contains the original (minimization) objective. Solvers may
# change the sense between solves while retaining the same evaluator.
function _objective_sign(d::Evaluator)
  s = d.model.sense
  return s == MOI.MIN_SENSE ? 1.0 : s == MOI.MAX_SENSE ? -1.0 : 0.0
end

function MOI.eval_objective(d::Evaluator, x)
  return _objective_sign(d) * NLPModels.obj(d.nlp, view(x, d.columns))
end

function MOI.eval_objective_gradient(d::Evaluator, g, x)
  NLPModels.grad!(d.nlp, view(x, d.columns), view(g, d.columns))
  g .*= _objective_sign(d)
  return
end

function MOI.eval_constraint(d::Evaluator, g, x)
  NLPModels.cons!(d.nlp, view(x, d.columns), view(g, d.rows))
  return
end

function MOI.jacobian_structure(d::Evaluator)
  rows, cols = NLPModels.jac_structure(d.nlp)
  return collect(zip(d.rows[rows], d.columns[cols]))
end

function MOI.eval_constraint_jacobian(d::Evaluator, J, x)
  NLPModels.jac_coord!(d.nlp, view(x, d.columns), J)
  return
end

function MOI.constraint_gradient_structure(d::Evaluator, i::Int)
  return [col for (row, col) in MOI.jacobian_structure(d) if row == i]
end

function MOI.eval_constraint_gradient(d::Evaluator, g, x, i::Int)
  row = findfirst(==(i), d.rows)
  grad = NLPModels.jth_congrad(d.nlp, view(x, d.columns), row)
  rows, cols = NLPModels.jac_structure(d.nlp)
  g .= grad[cols[rows .== row]]
  return
end

function MOI.hessian_lagrangian_structure(d::Evaluator)
  rows, cols = NLPModels.hess_structure(d.nlp)
  return [(max(i, j), min(i, j)) for (i, j) in zip(d.columns[rows], d.columns[cols])]
end

function MOI.eval_hessian_lagrangian(d::Evaluator, H, x, σ, μ)
  NLPModels.hess_coord!(
    d.nlp,
    view(x, d.columns),
    view(μ, d.rows),
    H;
    obj_weight = σ * _objective_sign(d),
  )
  return
end

function MOI.eval_constraint_jacobian_product(d::Evaluator, y, x, v)
  NLPModels.jprod!(d.nlp, view(x, d.columns), view(v, d.columns), view(y, d.rows))
  return
end

function MOI.eval_constraint_jacobian_transpose_product(d::Evaluator, y, x, v)
  NLPModels.jtprod!(d.nlp, view(x, d.columns), view(v, d.rows), view(y, d.columns))
  return
end

function MOI.eval_hessian_lagrangian_product(d::Evaluator, y, x, v, σ, μ)
  NLPModels.hprod!(
    d.nlp,
    view(x, d.columns),
    view(μ, d.rows),
    view(v, d.columns),
    view(y, d.columns);
    obj_weight = σ * _objective_sign(d),
  )
  return
end
