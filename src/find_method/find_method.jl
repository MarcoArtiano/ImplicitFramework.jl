function find_method(alg_implicit, alg_explicit::RKEX{N}, order; RealT = Float64, kwagrs... ) where {N}
  alg_implicit = Base.typename(typeof(alg_implicit)).wrapper{N}()
  RK = RKTableau(alg_explicit, RealT)
  residual = compute_residual(alg_implicit, RK, order)
  rkstages = stages(alg_explicit)
  x = ones(RealT, Int(1 + (N*N - N)/2))
  #x[2:end] .= zero(RealT)
#  x = RealT.([1.0,0, -3//4, -3//4])
  result = optimize(residual, x, BFGS())
  #result = optimize(residual, x, NelderMead())
  #result = optimize(residual, x, SimulatedAnnealing())
  gamma = Optim.minimizer(result)
 
  implicit_tableau = construct_implicit_tableau(alg_implicit, RK, gamma)
  residual_order = compute_order_conditions(alg_implicit, implicit_tableau, order)
  return implicit_tableau, residual_order
end 

function compute_residual(alg, RK, order_of_accuracy)
    return x -> begin
        implicit_tableau = construct_implicit_tableau(alg, RK, x)
        residual_order = compute_order_conditions(alg, implicit_tableau, order_of_accuracy)
	error_order = sum(abs2, residual_order)
        return error_order
    end
end

function test_sspknoth(alg_implicit = RosenbrockWolfbrandt(), alg_explicit = SSP3(), order = 2, RealT = Float64)
  alg_implicit = Base.typename(typeof(alg_implicit)).wrapper{3}()
  RK = RKTableau(alg_explicit, RealT)
  residual = compute_residual(alg_implicit, RK, order)
  rkstages = stages(alg_explicit)
  gamma = [1.0,0, -3//4, -3//4]
  implicit_tableau = construct_implicit_tableau(alg_implicit, RK, gamma)
  residual_order = compute_order_conditions(alg_implicit, implicit_tableau, order)
  return implicit_tableau, residual_order
end

