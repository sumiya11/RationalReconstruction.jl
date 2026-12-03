# Problems for DV.jl: functions giving (system, variables, parameters), over Nemo's QQ
using Nemo: QQ, ZZ, polynomial_ring as nemo_ring, evaluate, symbols

function dziobek()
    R, (r1, r2, r3, r4, s, k, d) = nemo_ring(QQ, ["r1", "r2", "r3", "r4", "s", "k", "d"];
                                             internal_ordering = :degrevlex)
    f1 = -k + d*r1^2 - d*r1*r2 - d*r1^2*r3 + d*r1*r2*r3 + k*r1^2*r4 - 2k*r1*r2*r4 + k*r2^2*r4
    f2 = -s + d*r2^2 - d*r1*r2 - d*r2^2*r4 + d*r1*r2*r4 + s*r2^2*r3 - 2s*r1*r2*r3 + s*r1^2*r3
    f3 = -2d - r3 + d*r3 + 2d*r1^2*r3
    f4 = -2d - r4 + d*r4 + 2d*r2^2*r4
    [f1, f2, f3, f4], [r1, r2, r3, r4], [s, k, d]
end

function kuramoto()
    R, (c1, c2, s1, s2, w1, w2) = nemo_ring(QQ, ["c1", "c2", "s1", "s2", "w1", "w2"];
                                            internal_ordering = :degrevlex)
    [(s1*c2 - c1*s2) + s1 - 3w1, (s2*c1 - c2*s1) + s2 - 3w2, s1^2 + c1^2 - 1, s2^2 + c2^2 - 1],
        [c1, c2, s1, s2], [w1, w2]
end

# a planar 3-RPR manipulator; h > 0: the same values up to 10^-h, with numbers of about h digits
function rpr(free; h = 0)
    names = ["p1", "p2", "f1", "f2", "c1", "c2"]
    free == :c12 || push!(names, "t")
    R, X = nemo_ring(QQ, names; internal_ordering = :degrevlex)
    p1, p2, f1, f2, c1, c2 = X[1:6]
    t = free == :c12 ? nothing : X[7]
    a2 = QQ(7, 5); a3 = QQ(7, 10); b3 = QQ(1); A3 = QQ(9, 10); B3 = QQ(3, 5)
    if h > 0
        rnd(x, k) = x + QQ(123457 * k + 89, 10^6 * ZZ(10)^h)
        a2, a3, b3, A3, B3 = rnd(a2, 1), rnd(a3, 2), rnd(b3, 3), rnd(A3, 4), rnd(B3, 5)
    end
    A2 = free == :c12A ? t : R(QQ(8, 5))
    c3 = free == :c123 ? t : R(1)
    g1 = f1^2 + f2^2 - 1
    g2 = p1^2 + p2^2 - 2*(a3*p1 + b3*p2)*f1 + 2*(b3*p1 - a3*p2)*f2 + a3^2 + b3^2 - c1
    g3 = p1^2 + p2^2 - 2*A2*p1 + 2*((a2 - a3)*p1 - b3*p2 + A2*a3 - A2*a2)*f1 +
         2*(b3*p1 + (a2 - a3)*p2 - A2*b3)*f2 + (a2 - a3)^2 + b3^2 + A2^2 - c2
    g4 = p1^2 + p2^2 - 2*(A3*p1 + B3*p2) + A3^2 + B3^2 - c3
    [g1, g2, g3, g4], [p1, p2, f1, f2], free == :c12 ? [c1, c2] : [c1, c2, t]
end

# a system of DiscriminantVariety.jl's Systems folder, its first nv variables the unknowns
function dv_file(name, nv)
    m = Module()
    Core.eval(m, :(using Nemo))
    Base.include(m, joinpath(pkgdir(DiscriminantVariety), "Systems", name * ".jl"))
    S = Base.invokelatest(() -> m.sys)
    R, xs = nemo_ring(QQ, symbols(parent(S[1])); internal_ordering = :degrevlex)
    S = [evaluate(f, xs) for f in S]
    S, xs[1:nv], xs[nv+1:end]
end

tripod() = dv_file("tripod_1_1_qz", 5)
stability() = dv_file("stability_bouzidi_rouillier", 2)
