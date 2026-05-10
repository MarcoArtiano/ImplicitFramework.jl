abstract type RKTableau end

abstract type RKImplicit{N} end

stages(::RKImplicit{N}) where {N} = N

@inline function eachstage(alg)
	return Base.OneTo(stages(alg))
end

include("explicit/explicit.jl")
include("rosenbrock_wolfbrandt/rosenbrock_wolfbrandt.jl")
