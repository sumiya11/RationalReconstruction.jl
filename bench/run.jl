# Runs bench/X.jl (GB, RUR, DV, ...) with this repository's RationalReconstruction.jl, each file
# in its own Julia process:
#
#     julia bench/run.jl [GB] [RUR] [DV] [--project ENV] [--threads N] [--label L]
#                        [--systems a,b,...] [--out FILE]
# ENV (default: bench) holds the versions of the other packages; it is copied to a temporary
# environment where RationalReconstruction is this repository. The output starts with the date,
# the machine, the threads and the exact stack, then one line per problem (see common.jl).

using TOML, Dates

const BENCH = @__DIR__
const REPO = dirname(BENCH)

function options(args)
    o = Dict{String,Any}("suites" => String[], "project" => BENCH, "threads" => "1", "label" => "",
                         "systems" => "", "out" => "")
    i = 1
    while i <= length(args)
        a = args[i]
        if startswith(a, "--") && haskey(o, a[3:end])
            o[a[3:end]] = args[i+=1]
        elseif isfile(joinpath(BENCH, a * ".jl"))
            push!(o["suites"], a)
        else
            error("unknown argument $a")
        end
        i += 1
    end
    isempty(o["suites"]) && (o["suites"] = ["GB", "RUR", "DV"])
    o
end

# a copy of the environment `dir`, its relative paths made absolute, RationalReconstruction here
function environment(dir)
    p = TOML.parsefile(joinpath(dir, "Project.toml"))
    src = get!(p, "sources", Dict{String,Any}())
    for (_, s) in src
        s isa Dict && haskey(s, "path") && (s["path"] = abspath(dir, s["path"]))
    end
    src["RationalReconstruction"] = Dict("path" => REPO)
    tmp = mktempdir()
    open(io -> TOML.print(io, p), joinpath(tmp, "Project.toml"), "w")
    m = joinpath(dir, "Manifest.toml")
    isfile(m) && cp(m, joinpath(tmp, "Manifest.toml"))
    run(`$(Base.julia_cmd()) --project=$tmp -e "using Pkg; Pkg.resolve(); Pkg.instantiate()"`)
    tmp
end

function main(args)
    o = options(args)
    env = environment(abspath(o["project"]))
    out = isempty(o["out"]) ? "" : abspath(o["out"])
    emit(s) = isempty(out) ? println(s) : open(io -> println(io, s), out, "a")
    emit("# " * Dates.format(now(), "yyyy-mm-dd HH:MM") * "  " * Sys.cpu_info()[1].model *
         "  julia $VERSION  threads " * o["threads"])
    stack = readchomp(`$(Base.julia_cmd()) --project=$env -e
                       "include(\"$(joinpath(BENCH, "common.jl"))\"); print_stack()"`)
    emit(stack)
    vars = ("BENCH_LABEL" => o["label"], "BENCH_SYSTEMS" => o["systems"], "BENCH_OUT" => out)
    for s in o["suites"]
        cmd = `$(Base.julia_cmd()) --project=$env -t $(o["threads"]) $(joinpath(BENCH, s * ".jl"))`
        p = run(ignorestatus(addenv(cmd, vars...)))
        success(p) || emit("# $s failed")
    end
end

main(ARGS)
