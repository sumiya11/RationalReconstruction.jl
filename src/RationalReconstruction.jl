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
       Frac, integers!,
       lift, LiftResult

const G = Base.GMP.MPZ
using FLINT_jll: libflint

"""
    Chains(n)

The state of the reconstruction of `n` vectors: per vector, the lcm of the
denominators found so far (its chain), whether its last coefficient found from
the top (from the bottom) was scaled by the denominator of its neighbour, and
`lo`, the first coefficient still open from the bottom, how many coefficients each
side has given, and the bits of the modulus at the last failure from the bottom.
"""
# the flags are Vector{Bool}, not BitVector: vectors lifted side by side write their own entries
struct Chains
    dens::Vector{BigInt}
    above::Vector{Bool}
    need::Vector{Int}
    below::Vector{Bool}
    lo::Vector{Int}
    ntop::Vector{Int}
    nbot::Vector{Int}
    failbot::Vector{Int}
    over::Vector{Vector{BigInt}}
    # Garner's conversion over the moduli seen, all below 2^32: per modulus p_t, the products
    # p_1⋯p_l mod p_t for l < t and the inverse of p_1⋯p_{t−1} mod p_t
    gmods::Vector{UInt64}
    grows::Vector{Vector{UInt64}}
    ginv::Vector{UInt64}
    # per vector, its chain's residues at those moduli, the chain they are of, and whether none is 0
    lres::Vector{Vector{UInt64}}
    lfor::Vector{BigInt}
    lunit::Vector{Bool}
end
Chains(n::Integer) = Chains(ones(BigInt, n), fill(false, n), zeros(Int, n), fill(false, n), ones(Int, n),
                            zeros(Int, n), zeros(Int, n), zeros(Int, n), [BigInt[] for _ in 1:n],
                            UInt64[], Vector{UInt64}[], UInt64[], [UInt64[] for _ in 1:n],
                            [BigInt(0) for _ in 1:n], fill(false, n))

# The Chinese remaindering of many vectors of residues modulo the same word-size moduli, by
# FLINT's subproduct tree (fmpz_comb, fmpz_multi_CRT_ui): quasi-linear in the number of moduli.
# The tree is shared; each task has its own temporary space and output.
mutable struct _Comb
    c::Vector{UInt64}       # fmpz_comb_struct (40 words in FLINT 3.x), room to spare
    primes::Vector{UInt64}
    function _Comb(moduli)
        x = new(zeros(UInt64, 128), UInt64.(moduli))
        ccall((:fmpz_comb_init, libflint), Cvoid, (Ptr{UInt64}, Ptr{UInt64}, Int), x.c, x.primes,
              length(x.primes))
        finalizer(y -> ccall((:fmpz_comb_clear, libflint), Cvoid, (Ptr{UInt64},), y.c), x)
    end
end
mutable struct _CombTemp
    t::Vector{UInt64}       # fmpz_comb_temp_struct (4 words), room to spare
    z::Base.RefValue{Int}   # an fmpz
    r::Vector{UInt64}       # the residues of one coefficient
    comb::_Comb
    function _CombTemp(comb::_Comb)
        x = new(zeros(UInt64, 16), Ref(0), Vector{UInt64}(undef, length(comb.primes)), comb)
        ccall((:fmpz_comb_temp_init, libflint), Cvoid, (Ptr{UInt64}, Ptr{UInt64}), x.t, comb.c)
        finalizer(x) do y
            ccall((:fmpz_comb_temp_clear, libflint), Cvoid, (Ptr{UInt64},), y.t)
            ccall((:fmpz_clear, libflint), Cvoid, (Ref{Int},), y.z)
        end
    end
end
# u = the residue in [0, M) of the residues r(k) modulo the moduli of the tree
function _crt_tree!(u::BigInt, ct::_CombTemp, r::F) where {F}
    @inbounds for k in eachindex(ct.r)
        ct.r[k] = UInt64(r(k))
    end
    GC.@preserve ct begin
        ccall((:fmpz_multi_CRT_ui, libflint), Cvoid, (Ref{Int}, Ptr{UInt64}, Ptr{UInt64}, Ptr{UInt64}, Cint),
              ct.z, ct.r, ct.comb.c, ct.t, 0)
        ccall((:fmpz_get_mpz, libflint), Cvoid, (Ref{BigInt}, Ref{Int}), u, ct.z)
    end
    u
end

# Garner's constants extended to `moduli`, which extend those seen (else taken afresh): false
# where a modulus is not below 2^32
function _garner!(ch::Chains, moduli)
    k = length(ch.gmods)
    if k > length(moduli) || any(t -> ch.gmods[t] != moduli[t], 1:k)
        empty!(ch.gmods); empty!(ch.grows); empty!(ch.ginv)
        foreach(empty!, ch.lres)
    end
    for t in (length(ch.gmods)+1):length(moduli)
        p = UInt64(moduli[t])
        p < UInt64(1) << 32 || return false
        row = Vector{UInt64}(undef, t - 1)
        m = UInt64(1)
        for l in 1:(t-1)
            row[l] = m
            m = m * (ch.gmods[l] % p) % p
        end
        push!(ch.gmods, p); push!(ch.grows, row); push!(ch.ginv, UInt64(invmod(m, p)))
    end
    true
end

# The residues of L, vector i's chain, at the first K moduli, extended or taken afresh as needed;
# nothing where one is 0
function _lres!(ch::Chains, i, L::BigInt, K)
    r = ch.lres[i]
    if ch.lfor[i] !== L
        empty!(r); ch.lfor[i] = L; ch.lunit[i] = true
    end
    for t in (length(r)+1):K
        x = _fdiv_ui(L, Culong(ch.gmods[t]))
        push!(r, x)
        iszero(x) && (ch.lunit[i] = false)
    end
    ch.lunit[i] ? r : nothing
end

# Garner's mixed radix digits of v ≡ img(t)·Lr[t] mod p_t, t ≤ K, into d, ended at the first
# digit 0 or p_t − 1 below the top (grobx, q-attempt-time.4): (1, n) where v is the value of
# the n digits before it, (2, n) where −v − 1 is that of their complements p − 1 − d, (0, K)
# where no digit ends it and the top is neither
function _gsmall!(d::Vector{UInt64}, ch::Chains, img::F, Lr, K) where {F}
    length(d) < K && resize!(d, K)
    P = ch.gmods
    @inbounds for t in 1:K
        p = P[t]
        x = UInt64(img(t)) % p * Lr[t] % p
        acc = UInt128(0)
        row = ch.grows[t]
        for l in 1:(t-1)
            acc += UInt128(d[l]) * row[l]
        end
        s = UInt64(acc % p)
        dt = (x + p - s) % p * ch.ginv[t] % p
        if dt == 0 || dt == p - 1
            t < K && return (dt == 0 ? 1 : 2, t - 1)
            return (dt == 0 ? 1 : 2, K - 1)
        end
        d[t] = dt
    end
    (0, K)
end

# v = the value of the first n digits of d over the moduli P, or minus one more than that of their
# complements where `high`: Horner's rule on 64-bit limbs in `limbs`, imported into v at once
function _gvalue!(v::BigInt, limbs::Vector{UInt64}, d, P, n, high::Bool)
    len = 0
    @inbounds for l in n:-1:1
        p = P[l]
        carry = UInt128(high ? p - 1 - d[l] : d[l])
        for k in 1:len
            t = UInt128(limbs[k]) * p + carry
            limbs[k] = t % UInt64
            carry = t >> 64
        end
        if carry != 0
            len += 1
            len > length(limbs) && resize!(limbs, 2len)
            limbs[len] = carry % UInt64
        end
    end
    ccall((:__gmpz_import, Base.GMP.libgmp), Cvoid,
          (Ref{BigInt}, Csize_t, Cint, Csize_t, Cint, Csize_t, Ptr{UInt64}), v, len, -1, 8, 0, 0, limbs)
    high && (G.add_ui!(v, v, 1); G.neg!(v, v))
    v
end

"""
    Frac(num, den)

The rational num/den, den > 0, not in lowest terms: what `accept` is given by
`crt_and_ratrec!(...; integers = true)`.
"""
struct Frac
    num::BigInt
    den::BigInt
end

"""
    integers!(table_zz, ch) -> dens

After `crt_and_ratrec!(...; integers = true)` has settled every coefficient: the
coefficients of vector i become the integers table_zz[i][j] over one denominator
dens[i], the vector's chain (grobx, q-rational-time.6: the numerators times the
last denominator over their own).
"""
function integers!(table_zz::Vector{Vector{BigInt}}, ch::Chains)
    for i in eachindex(table_zz)
        L = ch.dens[i]
        quo = IdDict{BigInt,BigInt}()
        for j in eachindex(table_zz[i])
            o = ch.over[i][j]
            o === L && continue
            q = get!(() -> (x = BigInt(); _divexact!(x, L, o)), quo, o)
            isone(q) || G.mul!(table_zz[i][j], table_zz[i][j], q)
        end
    end
    copy(ch.dens)
end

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

_addmul_ui!(acc::BigInt, x::BigInt, r::Culong) =
    ccall((:__gmpz_addmul_ui, Base.GMP.libgmp), Cvoid, (Ref{BigInt}, Ref{BigInt}, Culong), acc, x, r)

"""
    crt!(buf, M, mults, rems, tmp1 = BigInt(), tmp2 = BigInt()) -> buf

`buf` = the residue in [0, M) congruent to `rems[k]` modulo each modulus.
"""
function crt!(buf::BigInt, M::BigInt, mults::Vector{BigInt}, rems, tmp1::BigInt = BigInt(), tmp2::BigInt = BigInt())
    G.set_ui!(tmp1, 0)
    for (k, r) in enumerate(rems)
        if !signbit(r) && r <= typemax(Culong)
            _addmul_ui!(tmp1, mults[k], Culong(r))
        else
            G.mul!(tmp2, mults[k], BigInt(r))
            G.add!(tmp1, tmp2)
        end
    end
    G.fdiv_r!(buf, tmp1, M)
    buf
end

# Batch coefficients are passed to GMP's mpz_mul_si as signed C longs.
const _COF = Int128(1) << (8 * sizeof(Clong) - 2)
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
    b = _MQ()
    k = _mqrr!(b, M, v, T)
    k == 0 && return nothing
    (G.set(b.fn), G.set(b.fd)), (G.set(b.bn), G.set(b.bd))
end

# The buffers of mqrr, and the state of a pass stopped at its first quotient of at least 2^T
mutable struct _MQ
    r0::BigInt; r1::BigInt; r::BigInt; t0::BigInt; t1::BigInt; t::BigInt
    q::BigInt; x::BigInt; y::BigInt; z::BigInt; w::BigInt
    best::BigInt; bn::BigInt; bd::BigInt; fn::BigInt; fd::BigInt
    found::Bool
end
_MQ() = _MQ((BigInt() for _ in 1:16)..., false)

# x = a, 0 <= a < 2^127
function _set128!(x::BigInt, a::Int128)
    ccall((:__gmpz_import, Base.GMP.libgmp), Cvoid,
          (Ref{BigInt}, Csize_t, Cint, Csize_t, Cint, Csize_t, Ref{Int128}),
          x, 1, 1, sizeof(a), 0, 0, a)
    x
end

# mqrr in the buffers b: the pair before the first quotient of at least 2^T in (b.fn, b.fd),
# the one before the largest in (b.bn, b.bd); 0 where there is none, 1 where they are the
# same pair, else 2
function _mqrr!(bf::_MQ, M::BigInt, v::BigInt, T::Int)
    _mqrr_start!(bf, M, v)
    _mqrr_run!(bf, T, false)
end

function _mqrr_start!(bf::_MQ, M::BigInt, v::BigInt)
    G.set!(bf.r0, M); G.set!(bf.r1, v); G.set_si!(bf.t0, 0); G.set_si!(bf.t1, 1)
    G.set_si!(bf.best, 0)
    bf.found = false
end

# The pass of the Euclidean algorithm from the state in bf: to its end, or, where `first`,
# to just after the first quotient of at least 2^T, its pair in (bf.fn, bf.fd) (q-attempt-time.3
# of grobx: the rational before the first such quotient is tried before the largest is sought).
# 0 where the pass ended with no such quotient, 1 where the first and the largest give the
# same pair, else 2; where it stopped at the first, 1.
function _mqrr_run!(bf::_MQ, T::Int, first::Bool)
    r0, r1, r = bf.r0, bf.r1, bf.r
    t0, t1, t = bf.t0, bf.t1, bf.t
    q, x, y, z, w = bf.q, bf.x, bf.y, bf.z, bf.w
    stop = false
    while !iszero(r1)
        # Lehmer (Knuth, algorithm L) on the 125 leading bits: the quotients, as long as they are
        # those of the numbers and the cofactors stay within _COF, applied at once; a quotient of
        # at least 2^T ends the run, its step is made below in full
        n0 = Int(G.sizeinbase(r0, 2))
        if n0 <= 125
            # below 2^125 the remainders are machine integers: exact steps, the cofactors of
            # (t0, t1) applied before they would exceed _COF
            a, b = Int128(r0), Int128(r1)
            A, B, C, D = Int128(1), Int128(0), Int128(0), Int128(1)
            while b != 0
                q1 = _quo(a, b)
                (T < 125 && q1 >= Int128(1) << T) && break
                C2, D2 = A - q1 * C, B - q1 * D
                (abs(C2) > _COF || abs(D2) > _COF) && break
                A, C = C, C2
                B, D = D, D2
                a, b = b, a - q1 * b
            end
            if B != 0
                _set128!(r0, a); _set128!(r1, b)
                G.mul_si!(x, t0, Int(A)); G.mul_si!(y, t1, Int(B)); G.add!(x, y)
                G.mul_si!(z, t0, Int(C)); G.mul_si!(y, t1, Int(D)); G.add!(z, y)
                t0, t1, x, z = x, z, t0, t1
                continue
            end
        elseif n0 - Int(G.sizeinbase(r1, 2)) < 62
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
        if Int(G.sizeinbase(q, 2)) > T && G.cmp(q, bf.best) > 0
            G.set!(bf.best, q); G.set!(bf.bn, r1); G.set!(bf.bd, t1)
            if !bf.found
                G.set!(bf.fn, r1); G.set!(bf.fd, t1); bf.found = true
                stop = first
            end
        end
        G.mul!(t, q, t1); G.sub!(t, t0, t)
        r0, r1, r = r1, r, r0
        t0, t1, t = t1, t, t0
        stop && break
    end
    bf.r0, bf.r1, bf.r, bf.t0, bf.t1, bf.t, bf.x, bf.z = r0, r1, r, t0, t1, t, x, z
    stop && return 1
    bf.found || return 0
    G.cmp(bf.fn, bf.bn) == 0 && G.cmp(bf.fd, bf.bd) == 0 ? 1 : 2
end

"""
    threshold(M) -> T

MQRR's threshold for the modulus `M`: ⌈log₂ of the bit length of M⌉ + 10.
"""
threshold(M::BigInt) = ceil(Int, log2(ndigits(M, base = 2))) + 10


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
_fdiv_ui(x::BigInt, p::Culong) = ccall((:__gmpz_fdiv_ui, Base.GMP.libgmp), Culong, (Ref{BigInt}, Culong), x, p)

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
    mq::_MQ
    d::Vector{UInt64}
    limbs::Vector{UInt64}
    ct::Union{Nothing,_CombTemp}
end
_Work(M::BigInt, T::Int, comb = nothing) =
    _Work(BigInt(), BigInt(), BigInt(), BigInt(), BigInt(), BigInt(), M >> 1, (M - 1) >> (T + 1), _MQ(),
          UInt64[], zeros(UInt64, 8), comb === nothing ? nothing : _CombTemp(comb))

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

# With `integers`, the rational is given to `accept` as a Frac on the buffers of w, not in lowest
# terms: s/L, or (sign t)·r/(|t|·L) for MQRR's r/t (grobx, q-rational-time.4)
function _reconstruct(u::BigInt, L::BigInt, M::BigInt, T::Int, accept, w::_Work; full::Bool = true,
                      integers::Bool = false)
    v, s = w.v, w.s
    if isone(L)
        G.set!(v, u)
    else
        G.mul!(v, u, L)
        G.fdiv_r!(v, v, M)
    end
    G.cmp(v, w.half) > 0 ? G.sub!(s, v, M) : G.set!(s, v)
    if _cmpabs(s, w.small) <= 0
        c = integers ? Frac(s, L) : _over(s, L, w.g)
        return accept(c) ? (c, true, 0, nothing) : nothing
    end
    (iszero(v) || !full) && return nothing
    b = w.mq
    _mqrr_start!(b, M, v)
    _mqrr_run!(b, T, true) == 0 && return nothing
    for k in 1:2
        # the largest quotient's pair, where the first one's does not fit and differs from it
        k == 2 && _mqrr_run!(b, T, false) < 2 && break
        rk, tk = k == 1 ? (b.fn, b.fd) : (b.bn, b.bd)
        # rk/tk in lowest terms, over L: (sign tk)·rk / (|tk|·L), reduced by gcd(rk, L)
        G.gcd!(w.g, rk, tk)
        isone(w.g) || continue
        tk < 0 ? G.neg!(b.x, rk) : G.set!(b.x, rk)
        G.mul!(b.y, tk, L); b.y < 0 && G.neg!(b.y, b.y)
        c = integers ? Frac(b.x, b.y) : _over(b.x, b.y, w.g)
        # |tk| copied: abs would give tk itself, a buffer of w
        accept(c) && return (c, false, Int(G.sizeinbase(rk, 2)) + Int(G.sizeinbase(tk, 2)) + T,
                             tk < 0 ? -tk : G.set(tk))
    end
    nothing
end

"""
    fits(c, z, p) -> Bool

Whether the rational `c` reduces to `z` modulo the prime `p`.
"""
fits(c::Rational{BigInt}, z, p) = _fits(numerator(c), denominator(c), z, p)
fits(c::Frac, z, p) = _fits(c.num, c.den, z, p)
function _fits(n::BigInt, d::BigInt, z, p)
    q = UInt64(p)
    if q > typemax(Culong)
        m = BigInt(q)
        dp = mod(d, m)
        return !iszero(dp) && iszero(mod(n - BigInt(z) * dp, m))
    end
    word = Culong(q)
    dp = _fdiv_ui(d, word)
    !iszero(dp) && _fdiv_ui(n, word) == UInt64(mod(UInt128(z) * UInt128(dp), q))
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
all the chains. The attempt ends at the first vector that stays open; with
`ntasks > 1` the vectors are lifted side by side, taken in order, none beyond
the first that stays open (grobx's groups).

`crt = :tree` takes the residues modulo the product of the moduli by FLINT's
subproduct tree; `crt = :garner`, by Garner's digits in words with `integers`
(ended at the first digit 0 or p − 1), else by `crt!`.
"""
function crt_and_ratrec!(
    table_qq::Vector{Vector{Rational{BigInt}}},
    table_zz::Vector{Vector{BigInt}},
    images::AbstractVector,
    moduli::AbstractVector{<:Integer},
    idx::Vector{Int},
    ch::Chains,
    accept;
    ntasks::Int = 1,
    integers::Bool = false,
    crt::Symbol = :tree
)
    crt in (:tree, :garner) || throw(ArgumentError("crt_and_ratrec!: crt is :tree or :garner"))
    tree = crt === :tree
    K = length(moduli)
    M, mults = tree ? (prod(BigInt, moduli), nothing) : crt_precompute(moduli)
    comb = tree ? _Comb(moduli) : nothing
    # Garner: the conversion in words, where every modulus is below 2^32 and above 2^(T+1)
    gfast = !tree && integers && _garner!(ch, moduli) &&
            all(p -> p > UInt64(1) << (threshold(M) + 1), ch.gmods)
    if integers
        for i in eachindex(table_zz)
            length(ch.over[i]) == length(table_zz[i]) || (ch.over[i] = fill(ch.dens[i], length(table_zz[i])))
        end
    end
    T = threshold(M)
    Mbits = ndigits(M, base = 2)
    wk = _Work(M, T, comb)
    glob = reduce(lcm, ch.dens; init = BigInt(1))
    isopen(i) = idx[i] >= ch.lo[i]

    # coefficient j of vector i, its settled neighbour nb (0 if none), flag: the last one found
    # on this side was scaled by its neighbour; (rational, scaled by the neighbour, chain
    # changed, bits of MQRR) or nothing
    function try1(i, j, chain, nb, flag, wk = wk, gl = glob, dp = ch.dens, fast = gfast)
        # first over the chain, in words: the images times the chain's residues, converted by
        # Garner's digits to the first 0 or p − 1 (grobx, q-lift-growth-time.2, q-attempt-time.4)
        if fast && (Lr = _lres!(ch, i, chain, K)) !== nothing
            form, n = _gsmall!(wk.d, ch, t -> images[t][i][j], Lr, K)
            if form != 0
                # into the coefficient's own number, which keeps it where it fits
                c = Frac(_gvalue!(table_zz[i][j], wk.limbs, wk.d, ch.gmods, n, form == 2), chain)
                accept(i, j, c) && return (c, 1, false, 0, nothing)
            end
        end
        u = table_zz[i][j]
        if tree
            _crt_tree!(u, wk.ct, k -> images[k][i][j])
        else
            crt!(u, M, mults, (images[k][i][j] for k in eachindex(images)), wk.t1, wk.t2)
        end
        acc = c -> accept(i, j, c)
        da = nb == 0 ? chain : integers ? ch.over[i][nb] : denominator(table_qq[i][nb])
        # the chain of the vector before, a guess where the vectors share their denominators
        dg = i > 1 ? dp[i-1] : chain
        a_new, g_new = da != chain, dg != chain && dg != da
        G_new = gl != chain && gl != da && gl != dg
        # MQRR only where the modulus may be as large as the last MQRR of the vector needed
        full = Mbits >= ch.need[i]
        for k in (flag && a_new ? (2, 1, 3, 4) : (1, 2, 3, 4))
            k == 2 && !a_new && continue
            k == 3 && !g_new && continue
            k == 4 && !G_new && continue
            L = k == 1 ? chain : k == 2 ? da : k == 3 ? dg : gl
            r = _reconstruct(u, L, M, T, acc, wk; full = full, integers = integers)
            r === nothing && continue
            # the Frac is taken off the buffers of wk
            c = integers ? Frac(G.set(r[1].num), k == 1 && r[2] ? L : G.set(r[1].den)) : r[1]
            # the chain is unchanged where the rational was read as a small integer over it; over
            # the chain L, MQRR's n'/f gives the next chain L·f, the lcm of L and the rational's
            # denominator (grobx, q-attempt-time.1)
            return (c, k, !(k == 1 && r[2]), r[3], k == 1 ? r[4] : nothing)
        end
        nothing
    end
    # ser: the lcm of the chains kept up to date (not where vectors are settled side by side)
    function settled!(i, j, r, top, ser = true)
        if integers
            c, L = r[1], ch.dens[i]
            if r[5] !== nothing || (r[2] == 1 && !r[3])
                # over the chain, or MQRR's n'/f over it: n' over the next chain L·f
                if r[3]
                    ch.dens[i] = L * r[5]
                    ser && (glob = lcm(glob, ch.dens[i]))
                    # the residues of L·f: those of L times f's (grobx, q-attempt-time.2)
                    if gfast && ch.lfor[i] === L
                        rs = ch.lres[i]
                        for t in eachindex(rs)
                            p = ch.gmods[t]
                            rs[t] = rs[t] * _fdiv_ui(r[5], Culong(p)) % p
                            iszero(rs[t]) && (ch.lunit[i] = false)
                        end
                        ch.lfor[i] = ch.dens[i]
                    end
                end
                table_zz[i][j] = c.num
            else
                # scaled by another denominator: n/d in lowest terms, over lcm(L, d)
                g = gcd(c.num, c.den)
                n, d = div(c.num, g), div(c.den, g)
                q, rem = divrem(L, d)
                if !iszero(rem)
                    f = div(L, gcd(L, d))
                    ch.dens[i] = f * d
                    ser && (glob = lcm(glob, ch.dens[i]))
                    q = f
                end
                table_zz[i][j] = n * q
            end
            ch.over[i][j] = ch.dens[i]
        else
            table_qq[i][j] = r[1]
            if r[3]
                ch.dens[i] = r[5] === nothing ? lcm(ch.dens[i], denominator(r[1])) : ch.dens[i] * r[5]
                ser && (glob = lcm(glob, ch.dens[i]))
            end
        end
        r[4] > 0 && (ch.need[i] = r[4])
        if top
            ch.above[i] = r[2] == 2
            idx[i] = j - 1
            ch.ntop[i] += 1
        else
            ch.below[i] = r[2] == 2
            ch.lo[i] = j + 1
            ch.nbot[i] += 1
        end
        if !isopen(i)
            idx[i] = 0
            ch.lo[i] = 1
        end
    end
    topnb(i, j) = j < length(table_qq[i]) ? j + 1 : 0
    # from the top, one by one, while it settles
    function top!(i, wk = wk, gl = glob, dp = ch.dens, ser = true)
        while isopen(i)
            j = idx[i]
            r = try1(i, j, ch.dens[i], topnb(i, j), ch.above[i], wk, gl, dp)
            r === nothing && return
            settled!(i, j, r, true, ser)
        end
    end
    # from the bottom, one by one, while it settles; where the top has given more, the bottom is
    # tried again only once the modulus has grown by a quarter since its last failure
    function bottom!(i, wk = wk, gl = glob, dp = ch.dens, ser = true)
        ch.ntop[i] > ch.nbot[i] && 4 * Mbits < 5 * ch.failbot[i] && return
        while isopen(i)
            j = ch.lo[i]
            r = try1(i, j, ch.dens[i], j > 1 ? j - 1 : 0, ch.below[i], wk, gl, dp)
            r === nothing && (ch.failbot[i] = Mbits; return)
            settled!(i, j, r, false, ser)
        end
    end

    # the attempt ends at the first vector that stays open: the later ones, as a rule larger,
    # wait for more moduli (grobx, q-combine-threads.2: an attempt ends after the first group
    # that holds an element it did not keep)
    # (nvec, not n: try1 assigns its own n, which would be this one)
    nvec = length(table_zz)
    if ntasks <= 1 || count(isopen, 1:nvec) < 2
        for i in 1:nvec
            top!(i)
            bottom!(i)
            isopen(i) && return false
        end
        return all(iszero, idx)
    end
    # with ntasks > 1, the vectors side by side, taken in order by tasks with their own buffers;
    # none is taken beyond the first that stays open. What vectors share is read as it was at the
    # start: the chains (the vector before's guesses) and their lcm
    dp, g0 = copy(ch.dens), glob
    next, first_open = Threads.Atomic{Int}(1), Threads.Atomic{Int}(nvec + 1)
    @sync for _ in 1:ntasks
        Threads.@spawn begin
            w = _Work(M, T, comb)
            while (i = Threads.atomic_add!(next, 1)) <= nvec && i < first_open[]
                isopen(i) || continue
                top!(i, w, g0, dp, false)
                bottom!(i, w, g0, dp, false)
                isopen(i) && Threads.atomic_min!(first_open, i)
            end
        end
    end
    all(iszero, idx)
end


include("lift.jl")

end
