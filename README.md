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

No dependency beyond Julia's `BigInt` (GMP).

```julia
using RationalReconstruction
ch = Chains(length(vectors))
done = crt_and_ratrec!(table_qq, table_zz, images, moduli, idx, ch,
                       (i, j, c) -> fits(c, witness_image[i][j], witness_prime))
```
