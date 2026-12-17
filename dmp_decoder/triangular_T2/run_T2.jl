# DMP for the triangular code T2 = [9,2,5]: logical error rate with pruning, for one number
# of noisy rounds r, one physical error rate p = 10^-PEXP and a list of pruning cutoffs.
#
# Usage (from this folder):
#   julia --project=. run_T2.jl R PEXP CUTOFFS [NBRANCHES]
#     R          number of noisy rounds (the tree has r + 1 levels, the last is the final readout)
#     PEXP       p = 10^-PEXP, written with a decimal point (3.0, not 3)
#     CUTOFFS    comma-separated pruning cutoffs, e.g. 1e-8,1e-10 (0 = exact, no pruning)
#     NBRANCHES  optional, quick tests only: explore only the first NBRANCHES branches of
#                the first two rounds (the result is then partial)
#
# Workers: inside a Slurm job, one Julia worker per Slurm task (SlurmClusterManager);
# otherwise NWORKERS local workers (environment variable, default 0 = serial).
#
# Output: one row per cutoff appended to results/pruning_ps_r<R>plus1_p10-<PEXP>.csv, with
#   cutoff, log_err, upperbound, gap, percent_kept, elapsed_time
# log_err and upperbound bracket the exact logical error rate (equal for cutoff 0),
# gap = (upperbound - log_err) / log_err, and percent_kept is the share of full syndrome
# histories that were not pruned.

using CSV, Tables, Distributed

length(ARGS) in (3, 4) || error("usage: julia --project=. run_T2.jl R PEXP CUTOFFS [NBRANCHES]")
const R = parse(Int, ARGS[1])
const PEXP = ARGS[2]
const CUTOFFS = parse.(Float64, split(ARGS[3], ","))
const NBRANCHES = length(ARGS) == 4 ? parse(Int, ARGS[4]) : nothing
p_val = exp10(-parse(Float64, PEXP))

########### Workers ###########
if haskey(ENV, "SLURM_JOB_ID")
    using SlurmClusterManager
    addprocs(SlurmManager(); exeflags = "--project=$(Base.active_project())")
elseif parse(Int, get(ENV, "NWORKERS", "0")) > 0
    addprocs(parse(Int, ENV["NWORKERS"]); exeflags = "--project=$(Base.active_project())")
end
println("Processes: ", nprocs(), ", workers: ", nworkers(), ", threads per process: ", Threads.nthreads())

t = time()
@everywhere begin
    include(joinpath($(@__DIR__), "params.jl"))
    include(joinpath($(@__DIR__), "dmp_T2_core.jl"))
    const p = $p_val
    # First noisy round, computed once per process
    const states_first_layer = Dict(
        [(i, cond_state(i, initial, p)) for i in Iterators.product(fill(1:2, NA)...)]
    )
end
@info "Initialised all processes in $(round((time() - t) / 60, digits = 2)) minutes"
flush(stdout)

########### Tree search ###########
nr = R + 1
tot_syn = 2^(NA * nr)
branches = collect(Iterators.product(fill(1:2, 2 * NA)...))  # first two rounds
isnothing(NBRANCHES) || (branches = branches[1:NBRANCHES])

@show D ND NA nr p CUTOFFS length(branches)

mkpath(joinpath(@__DIR__, "results"))
filename = joinpath(@__DIR__, "results", "pruning_ps_r$(R)plus1_p10-$(PEXP).csv")
isfile(filename) || CSV.write(filename, Tables.table(
    reshape(["cutoff", "log_err", "upperbound", "gap", "percent_kept", "elapsed_time"], 1, :)),
    writeheader = false)

for cutoff in CUTOFFS
    start_time = time()
    vals = pmap(x -> f(x, p, cutoff, nr), branches)
    elapsed_time = time() - start_time

    log_err      = sum(v[1] for v in vals)
    bound_excess = sum(v[2] for v in vals)
    syn_skipped  = sum(v[3] for v in vals)

    upperbound   = log_err + bound_excess
    gap          = log_err == 0.0 ? 1.0 : bound_excess / log_err
    percent_kept = (1 - syn_skipped / tot_syn) * 100

    out_row = [cutoff, log_err, upperbound, gap, percent_kept, elapsed_time]
    @show out_row
    CSV.write(filename, Tables.table(out_row'), append = true)
    flush(stdout)
end
