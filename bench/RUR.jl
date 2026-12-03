# RationalUnivariateRepresentation.jl: zdim_parameterization with its defaults
using RationalUnivariateRepresentation, AbstractAlgebra
include("common.jl")

ring(vars) = polynomial_ring(QQ, vars; internal_ordering = :degrevlex)
const KW = Threads.nthreads() == 1 ? (;) :
           (parallelism = :multithreading, threads = Threads.nthreads())

function rur(sys)
    r, out = captured(() -> zdim_parameterization(sys; verbose = true, KW...))
    m = match(r"Nb Primes used :\s*(\d+)", out)
    m === nothing ? r : Counted(r, parse(Int, m[1]))
end

for name in ["hexapod", "crn", "katsura_9", "eco_11", "henrion6", "Fatsep3_6_6_8", "crauste-1",
             "katsura_10", "eco_12"]
    sys = read_ms(name, ring)
    @bench name rur(sys)
end
