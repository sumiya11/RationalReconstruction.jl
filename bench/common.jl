# Shared by the bench files: `@bench name expr` warms up on expr, times one run of it and prints
# a line: suite, name, label, threads, primes (where known), time in seconds, hash of the output.
# Set by the driver (run.jl): BENCH_LABEL, BENCH_SYSTEMS (comma separated, empty: all), BENCH_OUT.

using SHA, Printf, Pkg

const PROBLEMS = joinpath(@__DIR__, "problems")
const SUITE = splitext(basename(PROGRAM_FILE))[1]
const LABEL = get(ENV, "BENCH_LABEL", "")
const ONLY = filter(!isempty, split(get(ENV, "BENCH_SYSTEMS", ""), ','))

# a result with the number of primes used to get it
struct Counted
    result::Any
    primes::Int
end

hash10(x) = bytes2hex(sha1(string(x)))[1:10]

function _bench(name, f)
    isempty(ONLY) || name in ONLY || return
    f()
    r = nothing
    t = @elapsed r = f()
    primes = r isa Counted ? string(r.primes) : ""
    out = r isa Counted ? r.result : r
    line = @sprintf("%-4s %-16s %-8s threads %-2d primes %-5s time %9.2f  hash %s",
                    SUITE, name, LABEL, Threads.nthreads(), primes, t, hash10(out))
    o = get(ENV, "BENCH_OUT", "")
    isempty(o) ? println(line) : open(io -> println(io, line), o, "a")
    flush(stdout)
end

macro bench(name, ex)
    :(_bench($(esc(name)), () -> $(esc(ex))))
end

# a system of problems/NAME.ms (first line the variables, third the polynomials) in ring(vars)
function read_ms(name, ring)
    L = split(read(joinpath(PROBLEMS, name * ".ms"), String), '\n'; limit = 3)
    vars = String.(strip.(split(L[1], ',')))
    _, X = ring(vars)
    m = Module()
    for (v, x) in zip(vars, X)
        Core.eval(m, :($(Symbol(v)) = $x))
    end
    [Core.eval(m, Meta.parse(s)) for s in split(replace(L[3], r"\s" => ""), ',') if !isempty(s)]
end

# runs f() with its standard output in a string
function captured(f)
    file = tempname()
    r = open(io -> redirect_stdout(f, io), file, "w")
    out = read(file, String)
    rm(file)
    r, out
end

# the exact stack: version and source of each package (git commit, uncommitted changes)
function print_stack(io = stdout)
    names = ("Groebner", "RationalUnivariateRepresentation", "DiscriminantVariety",
             "RationalReconstruction", "AbstractAlgebra", "Nemo")
    lines = String[]
    for (_, d) in Pkg.dependencies()
        d.name in names || continue
        src = d.is_tracking_path ? d.source :
              d.is_tracking_repo ? "$(d.git_source) $(d.git_revision)" : "registry"
        if d.is_tracking_path && ispath(joinpath(d.source, ".git"))
            c = readchomp(`git -C $(d.source) rev-parse --short HEAD`)
            st = readchomp(`git -C $(d.source) status --porcelain --untracked-files=no`)
            dirty = !isempty(st)
            src *= " @ $c" * (dirty ? " + uncommitted changes" : "")
        end
        push!(lines, @sprintf("#   %-34s %-10s %s", d.name, string(d.version), src))
    end
    foreach(l -> println(io, l), sort(lines))
end
