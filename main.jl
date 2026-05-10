using Optim, LinearAlgebra, DoubleFloats
abstract type RKTableau end

struct EXButcher{MatrixType <: AbstractArray, VectorType <: AbstractArray} <: RKTableau
a::MatrixType
b::VectorType
c::VectorType
end

struct RosenbrockWolfbrandtButcher{MatrixType <: AbstractArray, VectorType <: AbstractArray} <: RKTableau
a::MatrixType
m::VectorType
c::MatrixType
gamma::MatrixType
## From now on these are needed only to evaluate the order conditions
alpha::MatrixType
b::VectorType
end

abstract type RKEX{N} end
abstract type RKImplicit{N} end

stages(::RKImplicit{N}) where {N} = N

struct RosenbrockWolfbrandt{N} <: RKImplicit{N} end
RosenbrockWolfbrandt() = RosenbrockWolfbrandt{0}()

stages(::RKEX{N}) where {N} = N

@inline function eachstage(alg)
	return Base.OneTo(stages(alg))
end

struct SSP2222 <: RKEX{2} end
function RKTableau(alg::SSP2222, RealT)
	nstage = stages(alg) 
    a = zeros(RealT, nstage, nstage)
    a[2, 1] = 1
    b = zeros(RealT, nstage)
    b[1] = 1 // 2
    b[2] = 1 // 2
    c = zeros(RealT, nstage)
    c[2] = 1
    return EXButcher(a, b, c)
end


struct SSP3 <: RKEX{3} end

function RKTableau(alg::SSP3, RealT)

	nstage = 3
    alpha = zeros(RealT, nstage, nstage)
    alpha[2, 1] = 1
    alpha[3, 1] = 1 // 4
    alpha[3, 2] = 1 // 4

    b = zeros(RealT, nstage)
    b[1] = 1 // 6
    b[2] = 1 // 6
    b[3] = 2 // 3

    return EXButcher(alpha, b, b)
end

function find_method(alg_implicit, alg_explicit::RKEX{N}, order; RealT = Float64, kwagrs... ) where {N}
  alg_implicit = Base.typename(typeof(alg_implicit)).wrapper{N}()
  RK = RKTableau(alg_explicit, RealT)
  residual = compute_residual(alg_implicit, RK, order)
  rkstages = stages(alg_explicit)
  x = ones(RealT, Int(1 + (N*N - N)/2))
  x = RealT.([1.0,0, -3//4, -3//4])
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

function residual_old(alg, x, RK, order)

        implicit_tableau = construct_implicit_tableau(alg, RK, x)

        residual_order = compute_order_conditions(alg, implicit_tableau, order)

        error_order = sum(abs2, residual_order)
        return err_order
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
