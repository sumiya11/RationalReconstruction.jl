# RationalReconstruction.jl

Multi-modular lifting of vectors of rationals: Chinese remaindering of their
images modulo word-size primes, then rational reconstruction coefficient by
coefficient, from both ends of each vector: from the top while it settles, then
from the bottom. Each vector keeps the chain of the denominators found so far; a
coefficient is scaled by that chain, by the denominator of its settled
neighbour, by the chain of the vector before, or by the lcm of all the chains,
read as an integer where the scaled residue is small, and otherwise
reconstructed by maximal quotient rational reconstruction (M. Monagan,
*Maximal quotient rational reconstruction: an almost optimal algorithm for
rational reconstruction*, ISSAC 2004). The caller decides which coefficients
to keep (`accept`), typically by their image modulo a witness prime.
`settled` lists the coefficients of a vector already found and `reopen!` opens
a vector again, for a caller that checks them against each new prime.

```julia
using RationalReconstruction
ch = Chains(length(vectors))
done = crt_and_ratrec!(table_qq, table_zz, images, moduli, idx, ch,
                       (i, j, c) -> fits(c, witness_image[i][j], witness_prime))
```

## The multi-modular loop

`lift` runs the whole loop around modular routines written by the caller, a
`learn` at one prime and an `apply` at the next ones: it chooses the primes,
runs the applies by blocks and threads, rejects the images of the wrong shape,
lifts the coefficients with `crt_and_ratrec!` and runs the final check.

### Images

The result of a modular computation is an image `(shape, values)`:

- `values` is a vector of vectors of residues: the coefficients that are lifted;
- `shape` is anything compared with `==`: what indexes the values (degrees,
  exponent vectors, lengths). Images whose shape differs from the learnt one are
  rejected.

### Interface

```julia
using RationalReconstruction
r = lift(learn, apply, check; block = 4, threads = 8, witness = (p, w))
r.qq        # the lifted vectors, Vector{Vector{Rational{BigInt}}}
r.primes    # the primes used, the learn prime first
r.trace     # what learn returned
```

- `learn(p) -> (trace, image)`, or `nothing` where `p` does not suit (the next
  prime is tried, up to `maxlearn` times);
- `apply(trace, ps) -> images`: one image, or `nothing` for a bad prime, per prime
  of the block `ps`. A routine that applies one prime at a time maps over `ps`;
- `check(qq, p) -> Bool`: the final check (for instance an evaluation modulo a
  large random prime); it may also throw its own error.

### The loop

1. The primes are taken downwards from `2^bits - 1`; `learn` runs at the first one.
2. Turns of primes: `turn(n)` primes after `n` primes used (`max(n ÷ 10, 2)` by
   default), rounded up to a multiple of `block * threads`.
3. With `threads > 1`, every task applies blocks with its own `copytrace(trace)`,
   the blocks taken dynamically, and the next turn is computed while the current one
   is lifted.
4. A turn whose images mostly have another shape than the learnt one means that the
   learn prime was unlucky: the loop starts again with a learn at the next prime.
5. The witness: a fixed `(p, values)` the lifted coefficients must reduce to, or
   the last image of each turn (`each = true`: every image of the turn, in turn).
   With `recheck = true` the coefficients found are checked against every witness,
   and a vector that disagrees is opened again.
6. The lift stops when every coefficient is found; `check` then decides.

### Users

| package | learn | apply | witness |
|---|---|---|---|
| RationalUnivariateRepresentation.jl | Groebner basis learnt, staircase, multiplication table, parameterization | Groebner apply on a block, parameterization per prime (and the split of the RUR) | fixed, a prime computed apart |
| DiscriminantVariety.jl | trace 1 (homogenized system), then trace 2 per kept ideal | trace 1 on a block, then trace 2 per ideal | each prime, with recheck |
