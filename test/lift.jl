img64(c, p) = UInt64(mod(numerator(c) * invmod(denominator(c), p), p))
reduce_mod(vecs, p) = [[img64(c, p) for c in v] for v in vecs]

rng = MersenneTwister(1)
L = big(rand(rng, 1:big(10)^40))
const VECS = [[big(rand(rng, -big(10)^60:big(10)^60)) // L for _ in 1:20],
              [big(rand(rng, -10^6:10^6)) // big(rand(rng, 1:10^4)) for _ in 1:15],
              [big(rand(rng, -big(10)^30:big(10)^30)) // big(1) for _ in 1:10]]
const SHAPE = map(length, VECS)

# fake modular routines: the trace counts its applies; `bad(p)` primes fail, `odd(p)` ones have
# another shape
function routines(; bad = p -> false, odd = p -> false)
    learn(p) = odd(p) ? (Ref(0), ([0], [UInt64[1]])) : (Ref(0), (SHAPE, reduce_mod(VECS, p)))
    function apply(tr, ps)
        tr[] += 1
        map(ps) do p
            bad(p) ? nothing : odd(p) ? ([0], [UInt64[1]]) : (SHAPE, reduce_mod(VECS, p))
        end
    end
    learn, apply
end

@testset "lift" begin
    @testset "fixed witness" begin
        learn, apply = routines(bad = p -> p % 7 == 1)
        w = UInt64(2)^29 - 3
        r = lift(learn, apply; witness = (w, reduce_mod(VECS, w)))
        @test r.qq == VECS && r.shape == SHAPE && r.trace[] > 0
        @test all(p -> p % 7 != 1, r.primes[2:end]) && r.primes[1] == UInt64(268435399)
        t = Threads.@spawn (w, reduce_mod(VECS, w))
        @test lift(learn, apply; witness = () -> fetch(t), threads = 4).qq == VECS
    end
    @testset "rolling witness, each, recheck" begin
        learn, apply = routines()
        for each in (false, true), recheck in (false, true)
            r = lift(learn, apply; each = each, recheck = recheck)
            @test r.qq == VECS
        end
    end
    @testset "blocks and threads" begin
        learn, apply = routines(bad = p -> p % 5 == 2)
        for block in (1, 4), threads in (1, 4)
            r = lift(learn, apply; block = block, threads = threads)
            @test r.qq == VECS && length(r.primes) == length(unique(r.primes))
        end
    end
    @testset "shapes: rejected primes, unlucky learn prime" begin
        learn, apply = routines(odd = p -> p % 11 == 3)
        r = lift(learn, apply)
        @test r.qq == VECS && all(p -> p % 11 != 3, r.primes)
        # the first prime gives another shape everywhere: learnt again at the next one
        first = UInt64(268435399)
        learn, apply = routines(odd = p -> p == first)
        @test lift(learn, apply).qq == VECS
        # the learn prime agrees with no other prime: the turn is rejected, then learnt again
        learn2(p) = p == first ? (Ref(0), ([0], [UInt64[1]])) : learn(p)
        r = lift(learn2, apply)
        @test r.qq == VECS && r.primes[1] != first
        # no prime suits the learn
        @test lift(p -> nothing, apply) === nothing
    end
    @testset "integers" begin
        learn, apply = routines(bad = p -> p % 5 == 2)
        for threads in (1, 4)
            r = lift(learn, apply; threads = threads, integers = true)
            @test [r.zz[i] .// r.dens[i] for i in eachindex(r.zz)] == VECS
            @test all(i -> r.qq[i] == r.zz[i], eachindex(r.zz))
        end
        @test_throws ArgumentError lift(learn, apply; integers = true, recheck = true)
    end
    @testset "crt: tree and garner" begin
        learn, apply = routines(bad = p -> p % 5 == 2)
        for crt in (:tree, :garner), integers in (false, true), threads in (1, 4)
            r = lift(learn, apply; threads, integers, crt)
            @test r.qq == VECS || [r.zz[i] .// r.dens[i] for i in eachindex(r.zz)] == VECS
        end
        @test_throws ArgumentError lift(learn, apply; crt = :other)
    end
    @testset "check, nothing to lift" begin
        learn, apply = routines()
        # a failed check opens every vector again: lifted afresh with the next turns
        nfail = Ref(0)
        r = lift(learn, apply, (qq, p) -> (nfail[] += 1) > 1)
        @test r.qq == VECS && nfail[] == 2
        @test_throws ErrorException lift(learn, apply, (qq, p) -> false; maxprimes = 200)
        @test_throws ErrorException lift(learn, apply; maxprimes = 2)
        r = lift(p -> (nothing, (Int[], Vector{UInt64}[])), (t, ps) -> [(Int[], Vector{UInt64}[]) for _ in ps])
        @test isempty(r.qq) && r.primes == [UInt64(268435399)]
    end
end
