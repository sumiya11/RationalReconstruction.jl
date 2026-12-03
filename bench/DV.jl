# DiscriminantVariety.jl: discriminant_variety
using DiscriminantVariety
include("common.jl")
include(joinpath(PROBLEMS, "dv.jl"))

dv(problem) = sort(string.(discriminant_variety(problem...)))

@bench "tripod" dv(tripod())
@bench "dziobek" dv(dziobek())
@bench "rpr3A" dv(rpr(:c12A))
