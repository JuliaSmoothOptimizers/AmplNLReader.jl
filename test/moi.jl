module TestMOI

using Test
import AmplNLReader
import Ipopt
import JuMP
import MathOptInterface as MOI
import LinearAlgebra
import SparseArrays

const F = MOI.ScalarNonlinearFunction
call(op, args...) = F(op, Any[args...])

function build(mode)
  model = MOI.Nonlinear.model(mode)
  a, b, c = MOI.add_variables(model, 3)
  MOI.set(model, MOI.ObjectiveFunction{F}(), call(:*, b, call(:^, c, 2)))
  MOI.set(model, MOI.ObjectiveSense(), MOI.MAX_SENSE)
  # NL groups rows by set and moves c (nonlinear in both objective and constraints) first.
  c1 = MOI.add_constraint(model, call(:^, a, 2), MOI.LessThan(10.0))
  c2 = MOI.add_constraint(model, call(:^, c, 3), MOI.EqualTo(8.0))
  c3 = MOI.add_constraint(model, call(:*, a, c), MOI.LessThan(6.0))
  d = MOI.Nonlinear.Evaluator(model, mode, [b, a, c])
  MOI.initialize(d, [:Grad, :Jac, :Hess, :JacVec, :HessVec])
  return model, d, (c1, c2, c3)
end

function coordinates(structure, values, n)
  rows = first.(structure)
  cols = last.(structure)
  return SparseArrays.sparse(rows, cols, values, n, n)
end

function derivatives(d, x, σ, μ)
  n = length(x)
  grad, g = zeros(n), zeros(n)
  MOI.eval_objective_gradient(d, grad, x)
  MOI.eval_constraint(d, g, x)
  j = MOI.jacobian_structure(d)
  J = zeros(length(j))
  MOI.eval_constraint_jacobian(d, J, x)
  h = MOI.hessian_lagrangian_structure(d)
  H = zeros(length(h))
  MOI.eval_hessian_lagrangian(d, H, x, σ, μ)
  return MOI.eval_objective(d, x), grad, g, coordinates(j, J, n), coordinates(h, H, n)
end

@testset "ASL derivative callbacks" begin
  mode = AmplNLReader.Mode()
  @test mode isa AmplNLReader.Mode
  model, d, cons = build(mode)
  _, reference, _ = build(MOI.Nonlinear.SparseReverseMode())
  x, μ, v = [0.5, 1.5, 2.5], [2.0, -3.0, 5.0], [-4.0, 1.0, 3.0]
  σ = 0.75
  expected = derivatives(reference, x, σ, μ)
  @test all(isapprox.(derivatives(d, x, σ, μ), expected))
  _, _, _, J, _ = expected
  y = similar(x)
  MOI.eval_constraint_jacobian_product(d, y, x, v)
  @test y ≈ J * v
  MOI.eval_constraint_jacobian_transpose_product(d, y, x, μ)
  @test y ≈ J' * μ
  # The first Hessian call at this point must use the new x, even if ASL cached an old x.
  x .+= 0.25
  _, _, _, _, H = derivatives(reference, x, σ, μ)
  MOI.eval_hessian_lagrangian_product(d, y, x, v, σ, μ)
  @test y ≈ LinearAlgebra.Symmetric(H, :L) * v

  inner = d.inner.inner
  _, _, _, J, _ = derivatives(reference, x, σ, μ)
  for i in eachindex(cons)
    cols = MOI.constraint_gradient_structure(inner, i)
    grad = zeros(length(cols))
    MOI.eval_constraint_gradient(inner, grad, x, i)
    @test grad ≈ J[i, cols]
  end
  @test_throws ErrorException MOI.initialize(inner, [:ExprGraph])
  MOI.initialize(d, [:Grad, :Jac, :Hess])
  @test all(isapprox.(derivatives(d, x, σ, μ), derivatives(reference, x, σ, μ)))

  c1, c2, c3 = cons
  @test MOI.get(model, MOI.NumberOfConstraints{F, MOI.LessThan{Float64}}()) == 2
  @test MOI.get(model, MOI.ListOfConstraintIndices{F, MOI.LessThan{Float64}}()) == [c1, c3]
  @test (F, MOI.EqualTo{Float64}) in MOI.get(model, MOI.ListOfConstraintTypesPresent())
  ops = MOI.get(model, MOI.ListOfSupportedNonlinearOperators())
  @test ops isa Vector{Symbol}
  @test :sin in ops
  @test MOI.get(model, MOI.ConstraintFunction(), c2).head == :^
  MOI.set(model, MOI.ConstraintSet(), c2, MOI.EqualTo(5.0))
  @test MOI.get(model, MOI.ConstraintSet(), c2) == MOI.EqualTo(5.0)
  @test MOI.Utilities.constraint_bounds(model).upper == [10, 5, 6]
  @test MOI.supports(model, MOI.ConstraintDualStart(), typeof(c3))
  MOI.set(model, MOI.ConstraintDualStart(), c3, 0.5)
  @test MOI.get(model, MOI.ConstraintDualStart(), c3) == 0.5
  @test MOI.Nonlinear.constraint_dual_starts(model) == [nothing, nothing, 0.5]
  @test MOI.get(model, MOI.ObjectiveFunctionType()) == F
  @test MOI.get(model, MOI.ObjectiveFunction{F}()).head == :*
  MOI.empty!(model)
  @test MOI.is_empty(model)
end

@testset "Rebuild after editing the nonlinear model" begin
  mode = AmplNLReader.Mode()
  model = MOI.Nonlinear.model(mode)
  x = MOI.add_variable(model)
  MOI.set(model, MOI.ObjectiveSense(), MOI.MIN_SENSE)
  MOI.set(model, MOI.ObjectiveFunction{F}(), call(:^, x, 2))
  c = MOI.add_constraint(model, call(:sin, x), MOI.GreaterThan(0.0))
  MOI.set(model, MOI.ConstraintDualStart(), c, 0.75)
  d = MOI.Nonlinear.Evaluator(model, mode)
  MOI.initialize(d, [:Grad, :Jac])
  @test MOI.eval_objective(d, [2.0]) == 4.0
  MOI.set(model, MOI.ObjectiveSense(), MOI.MAX_SENSE)
  @test MOI.eval_objective(d, [2.0]) == -4.0

  y = MOI.add_variable(model)
  MOI.set(model, MOI.ObjectiveFunction{F}(), call(:*, x, y))
  MOI.add_constraint(model, call(:^, y, 2), MOI.Interval(0.0, 10.0))
  d = MOI.Nonlinear.Evaluator(model, mode, [y, x])
  MOI.initialize(d, [:Grad, :Jac])
  @test MOI.eval_objective(d, [3.0, 2.0]) == -6.0
  g = zeros(2)
  MOI.eval_constraint(d, g, [3.0, 2.0])
  @test g ≈ [sin(2.0), 9.0]
  @test MOI.Nonlinear.constraint_dual_starts(model) == [0.75, nothing]
end

@testset "Quadratic objective and empty nonlinear block" begin
  mode = AmplNLReader.Mode()
  model = MOI.Nonlinear.model(mode)
  MOI.Nonlinear.set_objective(model, nothing)
  @test MOI.is_empty(model)
  @test MOI.Utilities.constraint_bounds(model) isa MOI.Utilities.Hyperrectangle{Float64}
  empty_evaluator = MOI.Nonlinear.Evaluator(model, mode, MOI.VariableIndex[])
  @test_throws ArgumentError MOI.initialize(empty_evaluator, Symbol[])
  x = MOI.add_variable(model)
  MOI.set(model, MOI.ObjectiveSense(), MOI.MIN_SENSE)
  MOI.set(model, MOI.ObjectiveFunction{F}(), call(:sin, x))
  quad = 2.0 * x * x
  MOI.set(model, MOI.ObjectiveFunction{typeof(quad)}(), quad)
  d = MOI.Nonlinear.Evaluator(model, mode, [x])
  MOI.initialize(d, [:Grad, :Jac, :Hess])
  @test MOI.eval_objective(d, [3.0]) == 18.0
  @test isempty(MOI.jacobian_structure(d))
  @test MOI.hessian_lagrangian_structure(d) == [(1, 1)]
  H = zeros(1)
  MOI.eval_hessian_lagrangian(d, H, [3.0], 0.5, Float64[])
  @test H == [2.0]
end

@testset "JuMP with Ipopt" begin
  m = JuMP.Model(Ipopt.Optimizer)
  JuMP.set_attribute(m, MOI.AutomaticDifferentiationBackend(), AmplNLReader.Mode())
  JuMP.set_silent(m)
  JuMP.@variable(m, x >= 0, start = 1.5)
  JuMP.@variable(m, p in JuMP.Parameter(2.0))
  JuMP.@constraint(m, log(x + 2) >= 0)
  JuMP.@objective(m, Min, exp(x - p) + exp(p - x))
  for target in [2.0, 3.0]
    JuMP.set_parameter_value(p, target)
    JuMP.optimize!(m)
    @test JuMP.is_solved_and_feasible(m)
    @test JuMP.value(x) ≈ target atol = 1e-5
    @test JuMP.objective_value(m) ≈ 2.0
  end
end

end
