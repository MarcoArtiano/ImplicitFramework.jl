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

## This function assumes constant diagonal gamma value for the Rosenbrock Method
# TODO: Add possibility to fix arbitrary gamma values
function construct_implicit_tableau(alg::RosenbrockWolfbrandt, RK::EXButcher, x)
    rkstages = stages(alg) 

    alpha = RK.a
    b = RK.b
    RealT = eltype(x)
    gamma = zeros(RealT, rkstages, rkstages)

    index = 2

    for i in eachstage(alg)
	    gamma[i,i] = x[1]
        for j in 1:i-1
	    gamma[i,j] = x[index] 
            index += 1
        end
    end
      inv_gamma = inv(gamma)
    a = alpha * inv_gamma
    m = transpose(b) * inv_gamma
    c = diagm(inv.(diag(gamma))) - inv_gamma
    return RosenbrockWolfbrandtButcher(a, transpose(m) ,c, gamma, alpha, b)
end

function compute_number_of_conditions(alg::RosenbrockWolfbrandt, order_of_accuracy)

  if order_of_accuracy == 1
    return 1
  elseif order_of_accuracy == 2
    return 3
  elseif order_of_accuracy == 3
    return 8
  end  
end

function compute_order_conditions(alg::RosenbrockWolfbrandt, RK, order_of_accuracy)
# (O1) Sum bj = 1

# (O2) Sum bjajk = 1/2
# (O2) Sum bjdjk = 0 

# (O3) Sum bjajkajl = 1/3
# (O3) Sum bjajkakl = 1/6
# (O3) Sum bjajkdkl = 0 
# (O3) Sum bjdjkakl = 0 
# (O3) Sum bjdjkdkl = 0 
  alpha = RK.alpha
  gamma = RK.gamma
  b = RK.b
  number_of_conditions = compute_number_of_conditions(alg, order_of_accuracy)
  residual_order = zeros(number_of_conditions)
  RealT = eltype(RK.a[1])
  o = zero(RealT)
# O1
  residual_order[1] = -1
  for i in eachstage(alg)
    residual_order[1] += b[i]
  end

  if order_of_accuracy == 1
    return residual_order
  end

# O2
  residual_order[2] = -1 // 2
  for i in eachstage(alg)
    t = o
    for j = 1 : i-1
      t += alpha[i,j]
    end
    residual_order[2] += b[i]*t
  end

  residual_order[3] = o
  for i in eachstage(alg)
    t = o
    for j = 1 : i
      t += gamma[i,j]
    end
    residual_order[3] += b[i]*t
  end
  if order_of_accuracy == 2
    return residual_order
  end

# O3
# (O3) Sum bjajkajl = 1/3
residual_order[4] = -1 // 3
for i in eachstage(alg)
    t = o
    for j in eachstage(alg)
      t = t + alpha[i,j]
    end
    residual_order[4] += b[i] * t^2
  end


# (O3) Sum bjajkakl = 1/6
  residual_order[5] = -1 // 6 
  for i in eachstage(alg)
    t1 = o
    for j in eachstage(alg)
      t2 = o
      for k in eachstage(alg)
        t2 += alpha[j,k]
      end
      t1 += alpha[i,j] * t2
    end
    residual_order[5] += b[i] * t1
  end

  residual_order[6] = o
  for i in eachstage(alg)
    t1 = o
    for j in eachstage(alg)
      t2 = o
      for k in eachstage(alg)
        t2 += gamma[j,k]
      end
      t1 += alpha[i,j] * t2
    end
    residual_order[6] +=  b[i] * t1
  end
  residual_order[7] = o
  for i in eachstage(alg)
    t1 = o
    for j in eachstage(alg)
      t2 = o
      for k in eachstage(alg)
        t2 += alpha[j,k]
      end
      t1 += gamma[i,j] * t2
    end
    residual_order[7] += b[i] * t1
  end
  residual_order[8] = o
  for i in eachstage(alg)
    t1 = o
    for j in eachstage(alg)
      t2 = o
      for k in eachstage(alg)
        t2 += gamma[j,k]
      end
      t1 += gamma[i,j] * t2
    end
    residual_order[8] += b[i] * t1
  end
  if order_of_accuracy == 3
    return residual_order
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
