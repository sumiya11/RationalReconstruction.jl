# The multi-modular loop around modular routines given by the caller: a `learn` at one prime,
# `apply`s at the next ones, by blocks and threads, the images filtered by their shape, lifted
# by `crt_and_ratrec!` and checked. An image is a pair `(shape, values)`: `shape` is compared
# with `==` (what indexes the values), `values` a vector of vectors of residues.

import Primes

"""
    LiftResult

`qq` the lifted vectors, `primes` the primes whose images were used (the
learn prime first), `trace` what `learn` returned, `shape` the shape lifted.
With `integers = true`: `zz` the integers over one denominator per vector,
`dens` (see `integers!`), and `qq[i][j] = zz[i][j] // 1`; else both empty.
"""
struct LiftResult{T}
    qq::Vector{Vector{Rational{BigInt}}}
    primes::Vector{UInt64}
    trace::T
    shape::Any
    zz::Vector{Vector{BigInt}}
    dens::Vector{BigInt}
end

# the smallest multiple of n that is at least x
_align(x, n) = n * cld(x, n)

# the next prime below p
_below(p) = UInt64(Primes.prevprime(p - 1))

"""
    lift(learn, apply, check; kwargs...) -> LiftResult or nothing

- `learn(p) -> (trace, image)`, or `nothing` where the prime does not suit;
- `apply(trace, ps) -> images`: one image (or `nothing`, a bad prime) per prime
  of the block `ps`, `length(ps) == block`;
- `check(qq, p) -> Bool`: the final check of the lifted vectors, `p` the last
  prime used; where it fails, every vector is opened again and the loop goes on.

Keywords:
- `bits = 28`: the primes are taken downwards from `2^bits - 1`, the learn
  prime first;
- `block = 1`: primes per call to `apply`;
- `threads = 1`: tasks applying blocks side by side, each with its own
  `copytrace(trace)`; the next turn is then computed while the current one
  is lifted;
- `turn = n -> max(n ÷ 10, 2)`: primes of the next turn, `n` primes used so
  far, rounded up to a multiple of `block * threads`;
- `witness = nothing`: a fixed witness `(p, values)` the lifted coefficients
  must reduce to, or a function returning it, called at the first
  reconstruction (the witness may then be computed meanwhile); otherwise the
  last image of each turn is the witness of the others (`each = true`: every
  image of the turn in turn);
- `recheck = false`: the settled coefficients are checked against each
  witness, and a vector that disagrees is opened again;
- `maxlearn = 3`: learns tried before giving up (`nothing` is returned);
- `relearn = 0.5`: a turn whose images have another shape than the learnt one
  in a larger proportion starts again with a learn at the next prime;
- `maxprimes = typemax(Int)`: an error is raised beyond this many primes;
- `integers = false`: the vectors lifted as integers over one denominator each
  (`crt_and_ratrec!(...; integers = true)`, then `integers!`);
- `crt = :tree`: the Chinese remaindering, by FLINT's subproduct tree, or `:garner`
  (Garner's digits in words with integers, else `crt!`);
- `log = (event, x) -> nothing`: called with `:bad` (a prime), `:turn` (primes
  used), `:check`, `:fail` (the check failed) and `:ok`.
"""
function lift(learn, apply, check = (qq, p) -> true;
              bits::Integer = 28, block::Integer = 1, threads::Integer = 1,
              turn = n -> max(n ÷ 10, 2), witness = nothing, each::Bool = false,
              recheck::Bool = false, copytrace = deepcopy, maxlearn::Integer = 3,
              relearn::Real = 0.5, maxprimes::Integer = typemax(Int), integers::Bool = false,
              crt::Symbol = :tree, log = (event, x) -> nothing)
    integers && recheck &&
        throw(ArgumentError("lift: recheck reads the rationals, not kept with integers"))
    crt in (:tree, :garner) || throw(ArgumentError("lift: crt is :tree or :garner"))
    src = UInt64(2)^bits
    while true
        L = _learn(learn, src, maxlearn)
        L === nothing && return nothing
        p0, trace, img0, src = L
        r = _lift_from(p0, trace, img0, src, apply, check, block, threads, turn, witness,
                       each, recheck, copytrace, relearn, maxprimes, integers, crt, log)
        r isa LiftResult && return r
        src = r     # relearn: the learn prime was unlucky
    end
end

function _learn(learn, src, maxlearn)
    for _ in 1:maxlearn
        p = _below(src)
        src = p
        r = learn(p)
        r === nothing && continue
        return (p, r[1], r[2], src)
    end
    nothing
end

# the images of the primes ps, by blocks, side by side on `threads` tasks (worker t applies with
# traces[t]); `stop` ends a turn that is no longer needed
function _turn(apply, traces, ps, block, stop)
    out = Vector{Any}(nothing, length(ps))
    nb = div(length(ps), block)
    if length(traces) == 1
        for k in 1:nb
            r = (k - 1) * block .+ (1:block)
            out[r] .= apply(traces[1], ps[r])
        end
        return out
    end
    next = Threads.Atomic{Int}(1)
    @sync for t in eachindex(traces)
        Threads.@spawn while !stop[] && (k = Threads.atomic_add!(next, 1)) <= nb
            r = (k - 1) * block .+ (1:block)
            out[r] .= apply(traces[t], ps[r])
        end
    end
    out
end

function _primes!(src, n)
    ps = Vector{UInt64}(undef, n)
    for k in 1:n
        src = _below(src)
        ps[k] = src
    end
    ps, src
end

function _lift_from(p0, trace, img0, src, apply, check, block, threads, turn, witness, each,
                    recheck, copytrace, relearn, maxprimes, integers, crt, log)
    shape0, v0 = img0
    used, images = UInt64[p0], Any[v0]
    qq = [Vector{Rational{BigInt}}(undef, length(v)) for v in v0]
    zz = [[BigInt(0) for _ in v] for v in v0]
    idx = [length(v) for v in v0]
    if all(iszero, idx)
        check(qq, p0) || error("lift: the check of the lifted vectors failed")
        return LiftResult(qq, used, trace, shape0, Vector{BigInt}[], BigInt[])
    end
    traces = threads > 1 ? map(fetch, [Threads.@spawn(copytrace(trace)) for _ in 1:threads]) : [trace]
    align = block * length(traces)
    ch = Chains(length(v0))
    pipelined = length(traces) > 1
    stop = Threads.Atomic{Bool}(false)
    run(ps) = pipelined ? Threads.@spawn(_turn(apply, traces, ps, block, stop)) :
                          _turn(apply, traces, ps, block, stop)
    ps, src = _primes!(src, _align(turn(1), align))
    cur = run(ps)
    while true
        out = fetch(cur)
        good, nshape = Int[], 0
        for k in eachindex(out)
            img = out[k]
            img === nothing && (log(:bad, ps[k]); continue)
            img[1] == shape0 || (nshape += 1; log(:bad, ps[k]); continue)
            push!(good, k)
        end
        if nshape > relearn * length(out)
            pipelined && (stop[] = true; wait(cur))
            return src
        end
        log(:turn, length(used) + length(good))
        nps, src = _primes!(src, _align(turn(length(used) + length(good)), align))
        pipelined && (cur = run(nps))
        done = false
        if witness !== nothing
            witness isa Function && (witness = witness())
            for k in good
                push!(used, ps[k]); push!(images, out[k][2])
            end
            done = _try!(qq, zz, images, used, idx, ch, witness, recheck, length(traces), integers,
                         crt)
        else
            wits = each ? good : (isempty(good) ? Int[] : [good[end]])
            for k in good
                if k in wits
                    done = _try!(qq, zz, images, used, idx, ch, (ps[k], out[k][2]), recheck,
                                 length(traces), integers, crt)
                    done && break
                end
                push!(used, ps[k]); push!(images, out[k][2])
            end
        end
        if done
            log(:check, nothing)
            dens = integers ? integers!(zz, ch) : BigInt[]
            if integers
                for i in eachindex(zz), j in eachindex(zz[i])
                    qq[i][j] = Base.unsafe_rational(zz[i][j], BigInt(1))
                end
            end
            if check(qq, used[end])
                pipelined && (stop[] = true; wait(cur))
                log(:ok, nothing)
                return LiftResult(qq, used, trace, shape0, integers ? zz : Vector{BigInt}[], dens)
            end
            # every vector opened again, lifted afresh with the next turns
            log(:fail, nothing)
            idx .= length.(zz)
            zz = [[BigInt(0) for _ in v] for v in v0]
            ch = Chains(length(v0))
        end
        if length(used) > maxprimes
            pipelined && (stop[] = true; wait(cur))
            error("lift: the lifting did not close with $maxprimes primes")
        end
        ps = nps
        pipelined || (cur = run(ps))
    end
end

# one reconstruction modulo the primes `used`, the coefficients kept where they reduce to the
# values of the witness (p, w)
function _try!(qq, zz, images, used, idx, ch, (p, w), recheck, ntasks, integers = false,
               crt = :tree)
    if recheck
        for i in eachindex(qq)
            n = length(qq[i])
            all(j -> fits(qq[i][j], w[i][j], p), settled(ch, idx, i, n)) || reopen!(ch, idx, i, n)
        end
    end
    # the images in a vector of their own type, not Any: the inner loops are then compiled for it
    crt_and_ratrec!(qq, zz, identity.(images), used, idx, ch, (i, j, c) -> fits(c, w[i][j], p);
                       ntasks = ntasks, integers = integers, crt = crt)
end
