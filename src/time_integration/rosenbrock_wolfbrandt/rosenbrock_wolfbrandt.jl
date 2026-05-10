struct RosenbrockWolfbrandtButcher{MatrixType <: AbstractArray, VectorType <: AbstractArray} <: RKTableau
a::MatrixType
m::VectorType
c::MatrixType
gamma::MatrixType
## From now on these are needed only to evaluate the order conditions
alpha::MatrixType
b::VectorType
end

struct RosenbrockWolfbrandt{N} <: RKImplicit{N} end

RosenbrockWolfbrandt() = RosenbrockWolfbrandt{0}()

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
	
  if order_of_accuracy >= 4
	@show "Order 4 and higher are not yet implemented"
  end

end
