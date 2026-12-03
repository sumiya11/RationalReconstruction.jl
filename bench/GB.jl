# Groebner.jl over Q
using Groebner, AbstractAlgebra
include("common.jl")

ring(vars) = polynomial_ring(QQ, vars; internal_ordering = :degrevlex)
# measured as grobx and msolve give it: integers over a denominator per element, no
# normalization, and one prime per word (_composite = 1)
isdefined(Groebner, :_INTEGERS) && (Groebner._INTEGERS[] = true)
gb(name) = groebner(read_ms(name, ring); tasks = Threads.nthreads(), _composite = 1)

for name in ["katsura_10", "chandra_11", "eco_12", "crauste-1", "katsura_11", "eco_13",
             "cp_d_3_n_6_p_6", "cp_d_3_n_6_p_2", "fab_4"]
    @bench name gb(name)
end
