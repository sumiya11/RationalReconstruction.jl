# RationalReconstruction.jl

[![CI](https://github.com/sumiya11/RationalReconstruction.jl/actions/workflows/ci.yml/badge.svg?branch=master)](https://github.com/sumiya11/RationalReconstruction.jl/actions/workflows/ci.yml)
[![Coverage](https://codecov.io/gh/sumiya11/RationalReconstruction.jl/branch/master/graph/badge.svg)](https://codecov.io/gh/sumiya11/RationalReconstruction.jl)

RationalReconstruction.jl recovers exact rational solutions from residuals modulo primes.

## Examples

<details>
<summary>Solving a linear system</summary>

We would like to solve a linear system `3x + y = 0` and `2y = 1` using the function `crt_and_ratrec!`.

```julia
using RationalReconstruction

# Solving 3x + y = 0 and 2y = 1 modulo prime p is easy:
function solution_mod(p)
    y = invmod(2, p)
    x = mod(-y * invmod(3, p), p)
    return [[x, y]]
end

# 1. Solve modulo three different primes:
primes = [101, 103, 107]
images = solution_mod.(primes)

# 2. Define the criterion to accept solution.
#    For example, must satisfy the equations.
accept(_, j, c) = j == 1 ? 6c == -1 : 2c == 1

# 3. Define buffers.
qq = [zeros(Rational{BigInt}, 2)]  # result will be written here
zz = [BigInt[0, 0]]                # workspace
chains = Chains(1)                 # workspace
idx = [2]                          # last unhandled coefficient

# 4. Try to lift to rationals, using progressively more primes.
for k in eachindex(primes)
    done = crt_and_ratrec!(qq, zz, images[1:k], primes[1:k], idx, chains, accept)
    done && break   # only passes at the third iteration
end
@assert qq[1] == [-1//6, 1//2]
```

Reusing the buffers, `idx`, and `chains` lets each round continue where the previous one stopped.

</details>

<details>
<summary>Computing a Gröbner basis</summary>

Compute a basis for `x^2 - y` and `2xy - 1` using the `lift` function:

```julia
import Groebner as GB
import RationalReconstruction as RR

monoms = [[[2, 0], [0, 1]], [[1, 1], [0, 0]]]
coeffs = [[1, -1], [2, -1]]
ring(p) = GB.PolyRing(2, GB.DegRevLex(), p)

function learn(p)
    trace, support, rows = GB.groebner_learn(ring(p), monoms, coeffs)
    return (trace, support), (support, rows)
end

function apply((trace, support), primes)
    map(primes) do p
        ok, rows = GB.groebner_apply!(trace, ring(p), monoms, coeffs)
        ok ? (support, rows) : nothing
    end
end

basis = RR.lift(learn, apply; bits = 15)
@assert (basis.shape, basis.qq) == GB.groebner(ring(0), monoms, coeffs)
```

</details>

<details>
<summary>Rational univariate representation</summary>

Compute a RUR of solutions using RationalUnivariateRepresentation.jl from [PACE](https://gitlab.inria.fr/newrur/RationalUnivariateRepresentation.jl#installation).

```julia
using RationalUnivariateRepresentation: zdim_parameterization
import AbstractAlgebra as AA
import RationalReconstruction as RR

function rur_image(p)
    _, (x, y) = AA.polynomial_ring(AA.GF(Int(p)), ["x", "y"])
    rows, sep = zdim_parameterization([x - y, 2y^2 - 1];
                                      get_separating_element = true, verbose = false)
    return (sep, length.(rows)), rows
end

rur = RR.lift(p -> (nothing, rur_image(p)), (_, primes) -> rur_image.(primes))
@assert rur.qq == [[-1//2, 0, 1], [1], [0, 0, 2]]
```

</details>

## References

- P. S. Wang, M. J. T. Guy, and J. H. Davenport (1982). “P-adic reconstruction of rational numbers.” *ACM SIGSAM Bulletin* 16(2), 2–3. [DOI](https://doi.org/10.1145/1089292.1089293)
- Michael Monagan (2004). “Maximal quotient rational reconstruction: an almost optimal algorithm for rational reconstruction.” *Proceedings of the 2004 International Symposium on Symbolic and Algebraic Computation* (ISSAC ’04), 243–249. [DOI](https://doi.org/10.1145/1005285.1005321)
- Christoph Lüders (2026). *grobx: Gröbner Bases in Rust*. [Project website](https://grobx.com)
