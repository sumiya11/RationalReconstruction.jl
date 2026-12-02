"""
    RationalReconstruction

Multi-modular lifting of vectors of rationals: Chinese remaindering of their
images modulo word-size primes, then rational reconstruction coefficient by
coefficient, each vector keeping the chain of the denominators found so far.

A coefficient is scaled by the chain of its vector, or by the denominator of
the coefficient before it, then read as an integer where the scaled residue is
small, else reconstructed by maximal quotient rational reconstruction (MQRR,
Monagan 2004). It is kept only where the caller accepts it, typically where it
reduces to its image modulo a witness prime left out of the lift.
"""
module RationalReconstruction

export Chains, crt_precompute, crt!, mqrr, reconstruct, fits, crt_and_ratrec!, settled, reopen!,
       lift, LiftResult

const G = Base.GMP.MPZ

"""
    Chains(n)

The state of the reconstruction of `n` vectors: per vector, the lcm of the
denominators found so far (its chain), whether its last coefficient found from
the top (from the bottom) was scaled by the denominator of its neighbour, and
`lo`, the first coefficient still open from the bottom, how many coefficients each
side has given, and the bits of the modulus at the last failure from the bottom.
"""
struct Chains
    dens::Vector{BigInt}
    above::BitVector
    need::Vector{Int}
    below::BitVector
    lo::Vector{Int}
    ntop::Vector{Int}
    nbot::Vector{Int}
    failbot::Vector{Int}
end
Chains(n::Integer) = Chains(ones(BigInt, n), falses(n), zeros(Int, n), falses(n), ones(Int, n),
                            zeros(Int, n), zeros(Int, n), zeros(Int, n))

"""
    settled(ch, idx, i, n) -> indices

The coefficients of vector `i` (of length `n`) already settled.
"""
settled(ch::Chains, idx, i, n) = idx[i] == 0 ? (1:n) : vcat(1:(ch.lo[i]-1), (idx[i]+1):n)

"""
    reopen!(ch, idx, i, n)

Vector `i` (of length `n`) open again, its chain started afresh.
"""
function reopen!(ch::Chains, idx, i, n)
    idx[i], ch.lo[i] = n, 1
    ch.dens[i], ch.above[i], ch.below[i], ch.need[i] = 1, false, false, 0
    ch.ntop[i], ch.nbot[i], ch.failbot[i] = 0, 0, 0
end

"""
    crt_precompute(moduli) -> (M, mults)

The product `M` of the pairwise coprime `moduli` and the multipliers
`mults[k] = (M/m_k)·((M/m_k)^{-1} mod m_k)`.
"""
function crt_precompute(moduli::AbstractVector{<:Integer})
    M = prod(BigInt, moduli)
    mults = Vector{BigInt}(undef, length(moduli))
    for k in eachindex(moduli)
        c = div(M, moduli[k])
        mults[k] = c * invmod(mod(c, moduli[k]), BigInt(moduli[k]))
    end
    M, mults
end

"""
    crt!(buf, M, mults, rems, tmp1 = BigInt(), tmp2 = BigInt()) -> buf

`buf` = the residue in [0, M) congruent to `rems[k]` modulo each modulus.
"""
function crt!(buf::BigInt, M::BigInt, mults::Vector{BigInt}, rems, tmp1::BigInt = BigInt(), tmp2::BigInt = BigInt())
    G.set_ui!(tmp1, 0)
    for (k, r) in enumerate(rems)
        G.mul_ui!(tmp2, mults[k], UInt(r))
        G.add!(tmp1, tmp2)
    end
    G.fdiv_r!(buf, tmp1, M)
    buf
end

const _COF = Int128(1) << 62
# floor(x / y), by subtraction for the small quotients, the most frequent ones
@inline function _quo(x::Int128, y::Int128)
    if x >= 0 && y > 0
        x < y && return Int128(0)
        x < 2y && return Int128(1)
        x < 3y && return Int128(2)
        x < 4y && return Int128(3)
    end
    fld(x, y)
end

"""
    mqrr(M, v, T) -> ((r, t), (r', t')) or nothing

One pass of the extended Euclidean algorithm on (M, v), 0 < v < M: the pair
r_k, t_k (r_k ≡ t_k v mod M) just before the first quotient at least 2^T, and
the one just before the largest quotient. `nothing` where no quotient reaches
2^T.
"""
function mqrr(M::BigInt, v::BigInt, T::Int)
    r0, r1, r = G.set(M), G.set(v), BigInt()
    t0, t1, t = BigInt(0), BigInt(1), BigInt()
    q, x, y, z, w = BigInt(), BigInt(), BigInt(), BigInt(), BigInt()
    bound = big(1) << T
    first = nothing
    best, bn, bd = BigInt(0), BigInt(), BigInt()
    while !iszero(r1)
        # Lehmer (Knuth, algorithm L) on the 125 leading bits: the quotients, as long as they are
        # those of the numbers and the cofactors stay below 2^62, applied at once; a quotient of
        # at least 2^T ends the run, its step is made below in full
        n0 = Int(G.sizeinbase(r0, 2))
        if n0 > 256 && n0 - Int(G.sizeinbase(r1, 2)) < 62
            sh = n0 - 125
            G.fdiv_q_2exp!(w, r0, sh); a = Int128(w)
            G.fdiv_q_2exp!(w, r1, sh); b = Int128(w)
            A, B, C, D = Int128(1), Int128(0), Int128(0), Int128(1)
            while b + C != 0 && b + D != 0
                q1 = _quo(a + A, b + C)
                q1 == _quo(a + B, b + D) || break
                (T < 125 && q1 >= Int128(1) << T) && break
                C2, D2 = A - q1 * C, B - q1 * D
                (abs(C2) > _COF || abs(D2) > _COF) && break
                A, C = C, C2
                B, D = D, D2
                a, b = b, a - q1 * b
            end
            if B != 0
                # (r0, r1) = (A r0 + B r1, C r0 + D r1), and the same for (t0, t1)
                G.mul_si!(x, r0, Int(A)); G.mul_si!(y, r1, Int(B)); G.add!(x, y)
                G.mul_si!(z, r0, Int(C)); G.mul_si!(y, r1, Int(D)); G.add!(z, y)
                r0, r1, x, z = x, z, r0, r1
                G.mul_si!(x, t0, Int(A)); G.mul_si!(y, t1, Int(B)); G.add!(x, y)
                G.mul_si!(z, t0, Int(C)); G.mul_si!(y, t1, Int(D)); G.add!(z, y)
                t0, t1, x, z = x, z, t0, t1
                continue
            end
        end
        G.tdiv_qr!(q, r, r0, r1)
        if G.cmp(q, bound) >= 0 && G.cmp(q, best) > 0
            G.set!(best, q); G.set!(bn, r1); G.set!(bd, t1)
            first === nothing && (first = (G.set(r1), G.set(t1)))
        end
        G.mul!(t, q, t1); G.sub!(t, t0, t)
        r0, r1, r = r1, r, r0
        t0, t1, t = t1, t, t0
    end
    first === nothing && return nothing
    first, (bn, bd)
end

"""
    threshold(M) -> T

MQRR's threshold for the modulus `M`: ⌈log₂ of the bit length of M⌉ + 10.
"""
threshold(M::BigInt) = ceil(Int, log2(ndigits(M, base = 2))) + 10

_as_rational(r::BigInt, t::BigInt) = isone(gcd(r, t)) ? (t < 0 ? -r : r) // abs(t) : nothing

"""
    reconstruct(u, L, M, T, accept) -> Rational{BigInt} or nothing

The rational c ≡ u mod M whose denominator is a multiple of `L` over some f:
v = u·L mod M is read as the integer of least absolute value where it is below
M/2^(T+1), else MQRR on v gives n/f; c = v/L or n/(f·L), returned where
`accept(c)` holds.
"""
function reconstruct(u::BigInt, L::BigInt, M::BigInt, T::Int, accept)
    r = _reconstruct(u, L, M, T, accept, _Work(M, T))
    r === nothing ? nothing : r[1]
end

# reconstruct, with a buffer; also returns whether the rational was read as a small
# integer over L (its denominator then divides L)
# |a| compared with |b|, and x mod p for a word p, without allocation (GMP)
_cmpabs(a::BigInt, b::BigInt) = ccall((:__gmpz_cmpabs, Base.GMP.libgmp), Cint, (Ref{BigInt}, Ref{BigInt}), a, b)
_fdiv_ui(x::BigInt, p::UInt64) = ccall((:__gmpz_fdiv_ui, Base.GMP.libgmp), Culong, (Ref{BigInt}, Culong), x, p)

# The buffers of one reconstruction: the residue, its scaled value, the signed value, a gcd,
# the two of crt!, and the bounds of the round (M/2, and M/2^(T+1) under which v is small)
struct _Work
    u::BigInt
    v::BigInt
    s::BigInt
    g::BigInt
    t1::BigInt
    t2::BigInt
    half::BigInt
    small::BigInt
end
_Work(M::BigInt, T::Int) = _Work(BigInt(), BigInt(), BigInt(), BigInt(), BigInt(), BigInt(), M >> 1, (M - 1) >> (T + 1))

# x = a / b where b divides a (GMP's mpz_divexact)
_divexact!(x::BigInt, a::BigInt, b::BigInt) =
    (ccall((:__gmpz_divexact, Base.GMP.libgmp), Cvoid, (Ref{BigInt}, Ref{BigInt}, Ref{BigInt}), x, a, b); x)

# s/L in lowest terms, L > 0, by exact divisions
function _over(s::BigInt, L::BigInt, g::BigInt = BigInt())
    isone(L) && return Base.unsafe_rational(G.set(s), BigInt(1))
    G.gcd!(g, s, L)
    isone(g) && return Base.unsafe_rational(G.set(s), G.set(L))
    n, d = BigInt(), BigInt()
    _divexact!(n, s, g); _divexact!(d, L, g)
    Base.unsafe_rational(n, d)
end

function _reconstruct(u::BigInt, L::BigInt, M::BigInt, T::Int, accept, w::_Work; full::Bool = true)
    v, s = w.v, w.s
    if isone(L)
        G.set!(v, u)
    else
        G.mul!(v, u, L)
        G.fdiv_r!(v, v, M)
    end
    G.cmp(v, w.half) > 0 ? G.sub!(s, v, M) : G.set!(s, v)
    if _cmpabs(s, w.small) <= 0
        c = _over(s, L, w.g)
        return accept(c) ? (c, true, 0) : nothing
    end
    (iszero(v) || !full) && return nothing
    m = mqrr(M, v, T)
    m === nothing && return nothing
    for (k, (rk, tk)) in enumerate(m)
        k == 2 && rk == m[1][1] && tk == m[1][2] && break
        r = _as_rational(rk, tk)
        r === nothing && continue
        c = numerator(r) // (denominator(r) * L)
        accept(c) && return (c, false, ndigits(rk, base = 2) + ndigits(tk, base = 2) + T)
    end
    nothing
end

"""
    fits(c, z, p) -> Bool

Whether the rational `c` reduces to `z` modulo the prime `p`.
"""
function fits(c::Rational{BigInt}, z, p)
    q = UInt64(p)
    dp = _fdiv_ui(denominator(c), q)
    !iszero(dp) && _fdiv_ui(numerator(c), q) == UInt64(mod(UInt128(z) * UInt128(dp), q))
end

"""
    crt_and_ratrec!(table_qq, table_zz, images, moduli, idx, chains, accept; ntasks = 1) -> Bool

Lift the vectors whose images modulo `moduli[k]` are `images[k]` (vector `i`,
coefficient `j`: `images[k][i][j]`), from both ends: from the top while it
settles, then from the bottom; `idx[i]` is the last coefficient of vector `i`
still open from the top (`0` once the vector is settled) and `chains.lo[i]` the
first one from the bottom. `table_zz` receives the residues modulo the product
of the moduli and `table_qq` the rationals. A coefficient is kept where
`accept(i, j, c)` holds. `chains` (`Chains`) carries the denominators from one
call to the next. Returns whether every coefficient is settled.

Each coefficient is tried scaled by the chain of its vector, by the denominator
of its settled neighbour, by the chain of the vector before, and by the lcm of
all the chains. With `ntasks > 1` and a modulus of at least 4000 bits, the top
of each vector is tried by windows of `ntasks` coefficients, doubled while
every coefficient settles, side by side; then the bottom, one by one.
"""
function crt_and_ratrec!(
    table_qq::Vector{Vector{Rational{BigInt}}},
    table_zz::Vector{Vector{BigInt}},
    images::AbstractVector,
    moduli::AbstractVector{<:Integer},
    idx::Vector{Int},
    ch::Chains,
    accept;
    ntasks::Int = 1
)
    M, mults = crt_precompute(moduli)
    T = threshold(M)
    Mbits = ndigits(M, base = 2)
    wk = _Work(M, T)
    glob = reduce(lcm, ch.dens; init = BigInt(1))
    isopen(i) = idx[i] >= ch.lo[i]

    # coefficient j of vector i, its settled neighbour nb (0 if none), flag: the last one found
    # on this side was scaled by its neighbour; (rational, scaled by the neighbour, chain
    # changed, bits of MQRR) or nothing
    function try1(i, j, chain, nb, flag, useneed = true, wk = wk, gl = glob)
        u = table_zz[i][j]
        crt!(u, M, mults, (images[k][i][j] for k in eachindex(images)), wk.t1, wk.t2)
        acc = c -> accept(i, j, c)
        da = nb > 0 ? denominator(table_qq[i][nb]) : chain
        # the chain of the vector before, a guess where the vectors share their denominators
        dg = i > 1 ? ch.dens[i-1] : chain
        a_new, g_new = da != chain, dg != chain && dg != da
        G_new = gl != chain && gl != da && gl != dg
        # MQRR only where the modulus may be as large as the last MQRR of the vector needed
        full = !useneed || Mbits >= ch.need[i]
        for k in (flag && a_new ? (2, 1, 3, 4) : (1, 2, 3, 4))
            k == 2 && !a_new && continue
            k == 3 && !g_new && continue
            k == 4 && !G_new && continue
            L = k == 1 ? chain : k == 2 ? da : k == 3 ? dg : gl
            r = _reconstruct(u, L, M, T, acc, wk; full = full)
            r === nothing && continue
            # the chain is unchanged where the rational was read as a small integer over it
            return (r[1], k == 2, !(k == 1 && r[2]), r[3])
        end
        nothing
    end
    function settled!(i, j, r, top)
        table_qq[i][j] = r[1]
        r[3] && (ch.dens[i] = lcm(ch.dens[i], denominator(r[1])); glob = lcm(glob, ch.dens[i]))
        r[4] > 0 && (ch.need[i] = r[4])
        if top
            ch.above[i] = r[2]
            idx[i] = j - 1
            ch.ntop[i] += 1
        else
            ch.below[i] = r[2]
            ch.lo[i] = j + 1
            ch.nbot[i] += 1
        end
        if !isopen(i)
            idx[i] = 0
            ch.lo[i] = 1
        end
    end
    topnb(i, j) = j < length(table_qq[i]) ? j + 1 : 0
    # from the bottom, one by one, while it settles; where the top has given more, the bottom is
    # tried again only once the modulus has grown by a quarter since its last failure
    function bottom!(i)
        ch.ntop[i] > ch.nbot[i] && 4 * Mbits < 5 * ch.failbot[i] && return
        while isopen(i)
            j = ch.lo[i]
            r = try1(i, j, ch.dens[i], j > 1 ? j - 1 : 0, ch.below[i])
            r === nothing && (ch.failbot[i] = Mbits; return)
            settled!(i, j, r, false)
        end
    end

    if ntasks <= 1 || Mbits < 4000
        for i in eachindex(table_zz)
            while isopen(i)
                j = idx[i]
                r = try1(i, j, ch.dens[i], topnb(i, j), ch.above[i])
                r === nothing && break
                settled!(i, j, r, true)
            end
            bottom!(i)
        end
        return all(iszero, idx)
    end

    w = zeros(Int, length(table_zz))
    for i in eachindex(table_zz)
        isopen(i) || continue
        j = idx[i]
        r = try1(i, j, ch.dens[i], topnb(i, j), ch.above[i])
        r === nothing && continue
        settled!(i, j, r, true)
        isopen(i) && (w[i] = ntasks)
    end
    while any(>(0), w)
        jobs = [(i, j) for i in eachindex(w) if w[i] > 0 for j in idx[i]:-1:max(ch.lo[i], idx[i] - w[i] + 1)]
        out = Vector{Any}(undef, length(jobs))
        d0, g0 = copy(ch.dens), glob
        Threads.@threads :dynamic for t in eachindex(jobs)
            i, j = jobs[t]
            out[t] = try1(i, j, d0[i], j == idx[i] ? topnb(i, j) : 0, ch.above[i], false, _Work(M, T), g0)
        end
        for t in eachindex(jobs)
            i, j = jobs[t]
            (w[i] > 0 && isopen(i) && j == idx[i]) || continue
            r = out[t] === nothing ? try1(i, j, ch.dens[i], topnb(i, j), ch.above[i], false) : out[t]
            r === nothing ? (w[i] = 0) : settled!(i, j, r, true)
        end
        for i in eachindex(w)
            w[i] > 0 && (w[i] = isopen(i) ? 2 * w[i] : 0)
        end
    end
    foreach(bottom!, eachindex(table_zz))
    all(iszero, idx)
end


include("lift.jl")

end
