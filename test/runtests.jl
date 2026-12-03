using RationalReconstruction, Test, Random

# primes below 2^28, downwards
function primes_below(x, n)
    ps = Int[]; p = x
    while length(ps) < n
        p -= 1
        all(d -> p % d != 0, 2:isqrt(p)) && push!(ps, p)
    end
    ps
end
img(c, p) = mod(numerator(c) * invmod(denominator(c), p), p)

const CRT = Ref(:tree)

# lifts `vecs`, adding `step` primes per round; the last prime of a round is the witness
function lift_vecs(vecs; step = 4, ntasks = 1, integers = false)
    ps = primes_below(2^28, 4000)
    qq = [zeros(Rational{BigInt}, length(v)) for v in vecs]
    zz = [[BigInt(0) for _ in v] for v in vecs]
    idx = [length(v) for v in vecs]
    ch = Chains(length(vecs))
    used = 0
    while true
        used += step
        used < 2 && continue
        moduli = ps[1:used-1]; w = ps[used]
        images = [[[img(c, p) for c in v] for v in vecs] for p in moduli]
        wit = [[img(c, w) for c in v] for v in vecs]
        ok = crt_and_ratrec!(qq, zz, images, moduli, idx, ch, (i, j, c) -> fits(c, wit[i][j], w);
                             ntasks = ntasks, integers = integers, crt = CRT[])
        ok || continue
        integers || return qq, used
        dens = integers!(zz, ch)
        return [[zz[i][j] // dens[i] for j in eachindex(zz[i])] for i in eachindex(zz)], used
    end
end

for crt in (:tree, :garner)
CRT[] = crt
@testset "RationalReconstruction, crt = $crt" begin
    @testset "mqrr" begin
        M = big(268435399) * big(268435367) * big(268435361)
        for c in (3 // big(7), -5 // big(123456789), big(2)^40 // big(3), 1 // big(2)^60)
            u = mod(numerator(c) * invmod(denominator(c), M), M)
            r = reconstruct(u, big(1), M, RationalReconstruction.threshold(M), x -> x == c)
            @test r == c
        end
    end
    @testset "crt" begin
        moduli = [268435399, 268435367, 268435361]
        M, mults = crt_precompute(moduli)
        x = big(123456789012345678901234)
        @test crt!(BigInt(), M, mults, [mod(x, m) for m in moduli]) == mod(x, M)
    end
    @testset "wide primes and residues" begin
        p = UInt64(4294967311)
        r = p - UInt64(1)
        @test fits(-big(1)//big(1), r, p)
        @test fits(-big(1)//big(2), r ÷ 2, p)
        @test !fits(-big(1)//big(2), r, p)
        @test !fits(big(1)//big(p), 0, p)

        M, mults = crt_precompute([p])
        @test crt!(BigInt(), M, mults, [r]) == big(r)
        @test crt!(BigInt(), M, mults, [-1]) == big(r)
        wide = UInt128(1) << 100
        @test crt!(BigInt(), M, mults, [wide]) == mod(big(wide), M)

        M, mults = crt_precompute(UInt64[3, p])
        @test crt!(BigInt(), M, mults, UInt64[2, r]) == M - 1
    end
    @testset "vectors" begin
        rng = MersenneTwister(1)
        # a shared denominator, its divisors in the coefficients, unbalanced sizes
        L = big(rand(rng, 1:big(10)^30)) * big(rand(rng, 1:big(10)^30))
        vecs = [[big(rand(rng, -big(10)^40:big(10)^40)) // L for _ in 1:30],
                [big(rand(rng, -10^5:10^5)) // (L * big(rand(rng, 1:big(10)^20))) for _ in 1:30],
                [big(rand(rng, -big(10)^60:big(10)^60)) // big(rand(rng, 1:10^3)) for _ in 1:30],
                [big(rand(rng, -10^9:10^9)) // big(1) for _ in 1:30]]
        qq, used = lift_vecs(vecs)
        @test qq == vecs
        qi, ui = lift_vecs(vecs; integers = true)
        @test qi == vecs
    end
    @testset "vectors side by side" begin
        rng = MersenneTwister(2)
        L = big(rand(rng, 1:big(10)^600))
        vecs = [[big(rand(rng, -big(10)^1500:big(10)^1500)) // L for _ in 1:60] for _ in 1:3]
        q1, u1 = lift_vecs(vecs; step = 16)
        q4, u4 = lift_vecs(vecs; step = 16, ntasks = 4)
        @test q1 == vecs && q4 == vecs
        qi, _ = lift_vecs(vecs; step = 16, ntasks = 4, integers = true)
        @test qi == vecs
    end
    @testset "side by side, chains growing" begin
        rng = MersenneTwister(4)
        # from the top, each coefficient brings a new factor to the denominator; all of a size,
        # they settle together
        n = 40
        fs = [big(rand(rng, big(10)^20:big(10)^21)) for _ in 1:n]
        v = [big(rand(rng, big(10)^(300 + 21 * (j - 1)):big(10)^(301 + 21 * (j - 1)))) //
             prod(fs[j:end]) for j in 1:n]
        for integers in (false, true)
            q, _ = lift_vecs([v, v]; step = 16, ntasks = 4, integers = integers)
            @test q == [v, v]
        end
    end
    @testset "side by side, many vectors, a prime per round" begin
        rng = MersenneTwister(5)
        L = big(rand(rng, big(10)^20:big(10)^21))
        vecs = [[big(rand(rng, -big(10)^(60 + 3i):big(10)^(60 + 3i))) // (L * big(rand(rng, 1:10^3)))
                 for _ in 1:20] for i in 1:30]
        for integers in (false, true)
            q, _ = lift_vecs(vecs; step = 1, ntasks = 2, integers = integers)
            @test q == vecs
        end
    end
    @testset "both ends, settled, reopen!" begin
        rng = MersenneTwister(3)
        # small coefficients at the bottom, a large one at the top: the bottom settles first
        v = vcat([big(rand(rng, -100:100)) // big(rand(rng, 1:100)) for _ in 1:10],
                 [big(rand(rng, -big(10)^300:big(10)^300)) // big(rand(rng, 1:big(10)^300))])
        ps = primes_below(2^28, 8)
        moduli, w = ps[1:7], ps[8]
        qq, zz, idx = [zeros(Rational{BigInt}, 11)], [[BigInt(0) for _ in 1:11]], [11]
        ch = Chains(1)
        ok = crt_and_ratrec!(qq, zz, [[[img(c, p) for c in v]] for p in moduli], moduli, idx, ch,
                             (i, j, c) -> fits(c, img(v[j], w), w))
        @test !ok && idx[1] == 11 && ch.lo[1] == 11
        @test settled(ch, idx, 1, 11) == collect(1:10) && qq[1][1:10] == v[1:10]
        reopen!(ch, idx, 1, 11)
        @test idx[1] == 11 && ch.lo[1] == 1 && isempty(settled(ch, idx, 1, 11))
        qq, used = lift_vecs([v, reverse(v)])
        @test qq == [v, reverse(v)]
    end
end
end

include("lift.jl")
