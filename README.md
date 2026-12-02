# RationalReconstruction.jl

[![CI](https://github.com/sumiya11/RationalReconstruction.jl/actions/workflows/ci.yml/badge.svg?branch=master)](https://github.com/sumiya11/RationalReconstruction.jl/actions/workflows/ci.yml)
[![Coverage](https://codecov.io/gh/sumiya11/RationalReconstruction.jl/branch/master/graph/badge.svg)](https://codecov.io/gh/sumiya11/RationalReconstruction.jl)

RationalReconstruction.jl recovers exact rational solutions from residuals modulo several primes.

The package uses Julia's built-in `BigInt` (GMP) and has no external dependencies.

## Example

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

# 3. Try to lift to rationals, using progressively more primes.
for k in eachindex(primes)
    done = crt_and_ratrec!(qq, zz, images[1:k], primes[1:k], idx, chains, accept)
    done && break   # only passes at the third iteration
end
@assert qq[1] == [-1//6, 1//2]
```

Reusing the buffers, `idx`, and `chains` lets each round continue where the previous one stopped.

## References

- P. S. Wang, M. J. T. Guy, and J. H. Davenport (1982). “P-adic reconstruction of rational numbers.” *ACM SIGSAM Bulletin* 16(2), 2–3. [DOI](https://doi.org/10.1145/1089292.1089293)
- Michael Monagan (2004). “Maximal quotient rational reconstruction: an almost optimal algorithm for rational reconstruction.” *Proceedings of the 2004 International Symposium on Symbolic and Algebraic Computation* (ISSAC ’04), 243–249. [DOI](https://doi.org/10.1145/1005285.1005321)
