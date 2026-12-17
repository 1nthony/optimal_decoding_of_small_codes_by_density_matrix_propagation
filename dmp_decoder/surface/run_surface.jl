# DMP for the distance-three rotated surface code: logical error rate of the Z- or X-memory
# experiment, for one number of noisy rounds r, one physical error rate p = 10^-PEXP and a
# list of pruning cutoffs.
#
# Usage (from this folder):
#   julia --project=. run_surface.jl B R PEXP CUTOFFS
#     B        experiment: z (Z-memory) or x (X-memory)
#     R        number of noisy rounds (the tree has r + 1 levels, the last is the final readout)
#     PEXP     p = 10^-PEXP, written with a decimal point (3.0, not 3)
#     CUTOFFS  comma-separated pruning cutoffs, e.g. 1e-12,1e-10 (0 = exact, no pruning)
#
# Workers: NWORKERS local worker processes (environment variable, default 0 = serial). They
# share the branches of the first round (16 branches, using the first-round symmetry), so
# they are used for r ≥ 2 only.
#
# Output: one row per cutoff appended to results/surface_<B>_r<R>plus1_p10-<PEXP>.csv, with
#   cutoff, log_err, upperbound, gap, percent_kept, elapsed_time
# log_err and upperbound bracket the exact logical error rate (equal for cutoff 0),
# gap = (upperbound - log_err) / log_err, and percent_kept is the share of full syndrome
# histories that were not pruned.

using Distributed

length(ARGS) == 4 || error("usage: julia --project=. run_surface.jl B R PEXP CUTOFFS")
const B = Symbol(lowercase(ARGS[1]))
const R = parse(Int, ARGS[2])
const PEXP = ARGS[3]
const CUTOFFS = parse.(Float64, split(ARGS[4], ","))
const P = exp10(-parse(Float64, PEXP))
B in (:z, :x) || error("B must be z or x, got $B")
R ≥ 1 || error("need at least one noisy round, got R = $R")

########### Workers ###########
const NWORKERS = R ≥ 2 ? parse(Int, get(ENV, "NWORKERS", "0")) : 0
NWORKERS > 0 && addprocs(NWORKERS; exeflags = ["--project=$(Base.active_project())", "--heap-size-hint=2G"])

@everywhere begin
    include(joinpath($(@__DIR__), "params_surface.jl"))
    include(joinpath($(@__DIR__), "dmp_surface_circuit.jl"))
end
println("Processes: ", nprocs(), ", workers: ", nworkers())

########### Tree search ###########
const NR = R + 1
const TOT_SYN = 2^(NA * R + NCHECKS)  # NA outcomes per noisy round, NCHECKS at the readout

function run(cutoff::Float64)
    NWORKERS == 0 && return logical_error_rate(P, NR, B; cutoff = cutoff, use_symmetry = true)
    p, nr, b = P, NR, B
    nodes = expand_node(root_node(p), p, nr, b; cutoff = cutoff, use_symmetry = true)  # first round
    vals = pmap(node -> f(node, p, cutoff, nr, b), nodes)
    return (sum(v[1] for v in vals), sum(v[2] for v in vals), sum(v[3] for v in vals))
end

@show B R P CUTOFFS

mkpath(joinpath(@__DIR__, "results"))
filename = joinpath(@__DIR__, "results", "surface_$(B)_r$(R)plus1_p10-$(PEXP).csv")
isfile(filename) || open(io -> println(io, "cutoff,log_err,upperbound,gap,percent_kept,elapsed_time"), filename, "w")

for cutoff in CUTOFFS
    start_time = time()
    log_err, pruned_mass, pruned_count = run(cutoff)
    elapsed_time = time() - start_time

    upperbound   = log_err + pruned_mass
    gap          = log_err == 0.0 ? 1.0 : pruned_mass / log_err
    percent_kept = (1 - pruned_count / TOT_SYN) * 100

    out_row = [cutoff, log_err, upperbound, gap, percent_kept, elapsed_time]
    @show out_row
    open(io -> println(io, join(out_row, ",")), filename, "a")
    flush(stdout)
end
