using LinearAlgebra, Ket, CSV, SparseArrays, Tables

# globally constant, single CNOT matrix
const CNOT = sparse([1 0 0 0; 0 1 0 0; 0 0 0 1; 0 0 1 0])

# Code distance and number of noisy rounds r (NR = r + 1 tree levels, the last being the
# final readout), set with the environment variables DMP_D and DMP_R (default d = r = 3)
const D = parse(Int, get(ENV, "DMP_D", "3"))
const CNOT_LIST1 = [[CNOT, i, i + D] for i in 1:D-1]
const CNOT_LIST2 = [[CNOT, i, i + D - 1] for i in 2:D]

# fixed params
const NR = parse(Int, get(ENV, "DMP_R", "3")) + 1
const N = 2 * D - 1
const NA = D - 1
const reset_noise = true
const circuit_noise = true
const meas_noise = true

# other
const ANCILLAS = sparse(ketbra(ket(1, 2^(D-1))))
const I_BIG = I(2^D)

const PROJECTORS = Dict{NTuple{NA,Int}, SparseMatrixCSC{Float64}}()

for idx in Iterators.product(fill(1:2, NA)...)
    t = Tuple(idx)                     # e.g. (1,2,1,...)
    # build the small ancilla projector
    ps = [ket(b, 2) for b in t]
    little = sparse(ketbra(kron(ps...)))
    # lift to the full n‑qubit projector by tensoring with I on data qubits
    bigproj = kron(I_BIG, little)
    PROJECTORS[t] = bigproj
end

"""
    apply_larger(op::AbstractMatrix, acts_on::Vector, nbr_of_qubits::Int)

From an operator `op`, construct an `nbr_of_qubits`-qubit operator that applies `op` to the
qubits in `acts_on`, while leaving the other qubits unaffected.

# Example
```jldoctest
julia> apply_larger(cnot(), [1, 3], 3)
8×8 Matrix{Int64}:
 1  0  0  0  0  0  0  0
 0  1  0  0  0  0  0  0
 0  0  1  0  0  0  0  0
 0  0  0  1  0  0  0  0
 0  0  0  0  0  1  0  0
 0  0  0  0  1  0  0  0
 0  0  0  0  0  0  0  1
 0  0  0  0  0  0  1  0
```
"""
function apply_larger(
    op::AbstractMatrix,
    acts_on::Vector
)::AbstractMatrix
    remaining_qubits = setdiff(1:N, acts_on)
    perm = invperm(vcat(acts_on, remaining_qubits))
    n = length(remaining_qubits)
    return permute_systems(kron(op, I(2^n)), perm, fill(2, N))
end


"""
    circuit_gates(state_initial::AbstractMatrix, gates::Vector)

Applies a sequence of gates to a quantum state.

# Arguments
- `state_initial::AbstractMatrix`: The initial quantum state as a density operator.
- `gates::Vector`: A vector of gates to apply, where each gate is represented by a vector: `[gate, i...]`, where `gate` is the gate operator, and `i...` are the indices of the qubits it acts on.

# Examples
```jldoctest
julia> circuit_gates(ketbra(ket(1, 8)),
    [[cnot(), 1, 2],
    [cnot(), 1, 3],
    [pauli(3), 1]]
)
8×8 Matrix{ComplexF64}:
1.0+0.0im  0.0+0.0im  0.0+0.0im  0.0+0.0im  0.0+0.0im  0.0+0.0im  0.0+0.0im  0.0+0.0im
0.0+0.0im  0.0+0.0im  0.0+0.0im  0.0+0.0im  0.0+0.0im  0.0+0.0im  0.0+0.0im  0.0+0.0im
0.0+0.0im  0.0+0.0im  0.0+0.0im  0.0+0.0im  0.0+0.0im  0.0+0.0im  0.0+0.0im  0.0+0.0im
0.0+0.0im  0.0+0.0im  0.0+0.0im  0.0+0.0im  0.0+0.0im  0.0+0.0im  0.0+0.0im  0.0+0.0im
0.0+0.0im  0.0+0.0im  0.0+0.0im  0.0+0.0im  0.0+0.0im  0.0+0.0im  0.0+0.0im  0.0+0.0im
0.0+0.0im  0.0+0.0im  0.0+0.0im  0.0+0.0im  0.0+0.0im  0.0+0.0im  0.0+0.0im  0.0+0.0im
0.0+0.0im  0.0+0.0im  0.0+0.0im  0.0+0.0im  0.0+0.0im  0.0+0.0im  0.0+0.0im  0.0+0.0im
0.0+0.0im  0.0+0.0im  0.0+0.0im  0.0+0.0im  0.0+0.0im  0.0+0.0im  0.0+0.0im  0.0+0.0im
```
"""
function circuit_gates(state_initial::AbstractMatrix, gates::Vector)::AbstractMatrix
    ρ = state_initial

    # Apply the gates
    for g in gates
        op = apply_larger(g[1], Int.(g[2:end]))
        ρ = op * ρ * op'
    end

    return ρ
end


function largerx(i::Int, n::Int)
    return kron(I(2^(i-1)), sparse([1, 2], [2, 1], [1, 1]), I(2^(n-i)))
end


"""
    depolx(state::AbstractMatrix, p::Float64, acts_on::Vector{Int64}, xz::Int=1)

Apply a single-qubit Pauli noise channel to a qubit in `acts_on` on the density operator `state`.
The noise is defined as an application of a Pauli operator `xz` with a probability `p`.
"""
function depolx(state::AbstractMatrix, p::Float64, acts_on::Int64)::AbstractMatrix
    n = Int(log2(size(state)[1]))
    x = largerx(acts_on, n)
    return (1-p) * state + p * (x * state * x')
end


"""
    depol_multx(state::AbstractMatrix, p::Float64, acts_on::Vector, noise::Int=0)
    -> AbstractMatrix

Apply multiple noise channels sequentially to a quantum state. For each subset of
qubits specified in `acts_on`, the `depol` function is applied, where `noise` determines the
type of noise model (refer to `depoltot` and `depoli` for details).
"""
function depol_multx(state::AbstractMatrix, p::Float64, acts_on::AbstractVector{Int})::AbstractMatrix
    ρ = state
    n = Int(log2(size(state)[1]))
    for qubit in acts_on
        x = largerx(qubit, n)
        ρ = (1-p) * ρ + p * (x * ρ * x')
    end
    return ρ
end


"""
    initial(d::Int; noise::Bool=false) -> AbstractMatrix

Prepare a `d`-qubit quantum state ``|0...0⟩⟨0...0|``.
"""
function initial()::AbstractMatrix
    ρ = sparse([1], [1], [1], 2^D, 2^D)
    return ρ
end


"""
    state_postgates(p::Float64, d::Int, state::AbstractArray; noise::Bool=false)
    -> AbstractMatrix

Return a `2 * d - 1`-qubit state after a round of repetition code.

# Arguments
- `p::Float64`: The bitflip probability.
- `d::Int`: The code distance.
- `state::AbstractArray`: The initial input state. Must be of `2 * d - 1`-qubits.
- `noise::Bool` (optional): Whether to apply bitflip noise after each layer of CNOT gates.
  Defaults to `false`.

# Returns
- `AbstractMatrix`: The resulting quantum state after applying the quantum circuit and
  optional noise.
"""
function state_postgates(state::AbstractMatrix)::AbstractMatrix
    ρ = state

    # First CNOTs
    ρ = circuit_gates(
        ρ,
        CNOT_LIST1
    )

    # Second CNOTs
    ρ = circuit_gates(
        ρ,
        CNOT_LIST2
    )

    return ρ
end

function state_postgates(p::Float64, state::AbstractMatrix)::AbstractMatrix
    ρ = state

    q = (1-sqrt(1-4*p/3))/2 # Depolarizing parameter

    # First CNOTs
    # Noise on control
    ρ = depol_multx(ρ, q, 1:D-1)
    # Gates
    ρ = circuit_gates(
        ρ,
        CNOT_LIST1
    )
    # Noise on control and targets
    ρ = depol_multx(ρ, q, setdiff(1:(2D - 1), D))
    # Idle noise
    ρ = depolx(ρ, p, D)


    # Second CNOTs
    # Noise on control
    ρ = depol_multx(ρ, q, 2:D)
    # Gates
    ρ = circuit_gates(
        ρ,
        CNOT_LIST2
    )
    # Noise on control and targets
    ρ = depol_multx(ρ, q, 2:(2D-1))
    # Idle noise
    ρ = depolx(ρ, p, 1)

    return ρ
end


function cond_state(synd::NTuple{NA, Int}, state::AbstractMatrix, p::Float64)::AbstractMatrix

    # If reset noise, depolarise the physical qubits
    if reset_noise
        ρ = kron(depol_multx(state, p, 1:D), depol_multx(ANCILLAS, p, 1:D-1))
    else
        ρ = kron(state, ANCILLAS)  # Append the ancillas
    end
    # The `n`-qubit state goes through one round of cnots to copy info on the ancillas
    if circuit_noise
        ρ = state_postgates(p, ρ)
    else
        ρ = state_postgates(ρ)
    end
    # If there is measurement noise, the ancillas are depolarised
    if meas_noise
        ρ = depol_multx(ρ, p, D+1:N)
    end
    # If there is circuit noise, the data are depolarised (idle)
    if circuit_noise
        ρ = depol_multx(ρ, p, 1:D)
    end

    # Setting the probs of the outcome `synd`
    # For each ancilla, the outcome 1 (2) is associated to the projector on |0⟩ (|1⟩).
    # For the outcome [1, 2, 1, 1], the associated projector will be on |0100⟩.

    ρ = PROJECTORS[synd] * ρ * PROJECTORS[synd]  # Post-meas. state NOT NORMALISED
    # Delete the ancilla qubits and return the state
    return partial_trace(ρ, D+1:N, fill(2, N))
end

function cond_state_last_round(synd::NTuple{NA, Int}, state::AbstractMatrix)::AbstractMatrix

    # The measurement ancillas are in the state |0...0⟩, no preparation noise

    ρ = kron(state, ANCILLAS)  # Append the ancillas
    # The `n`-qubit state goes through one round of cnots to copy info on the ancillas
    ρ = state_postgates(ρ)

    # Creating the projector for the outcome `synd`

    ρ = PROJECTORS[synd] * ρ * PROJECTORS[synd]  # Post-meas. state NOT NORMALISED
    # Delete the ancilla qubits and return the state
    return partial_trace(ρ, D+1:N, fill(2, N))
end


function find_error_rate(ρ::AbstractMatrix)::Float64
    return tr(ρ) - maximum(diag(ρ))
end

function dfs_error_sum!(state::AbstractMatrix, prefix::Vector{Int}, depth::Int, p::Float64)
    if depth == NA * NR
        return find_error_rate(state)
    else
        total = 0.0
        for indices in Iterators.product(fill(1:2, NA)...)
            prefix[depth+1:depth+NA] .= indices
            new_state = depth == NA * (NR - 1) ?
                        cond_state_last_round(indices, state) :
                        cond_state(indices, state, p)
            total += dfs_error_sum!(new_state, prefix, depth + NA, p)
        end
        return total
    end
end

function dfs_error_parallel(state::AbstractMatrix, p::Float64)::Float64
    depth = 0
    synd_length = NA * NR
    indices = fill(nothing, fill(2, NA)...)
    branches = CartesianIndices(indices)
    total = zeros(Float64, length(branches))  # One accumulator per first-round branch
    Threads.@threads for k in 1:length(branches)
        i = Tuple(branches[k])
        # Init prefix
        local prefix = Vector{Int}(undef, synd_length)
        prefix[1:NA] .= i
        # Compute first conditional state
        local new_state = cond_state(i, state, p)
        # DFS down this branch
        local partial = dfs_error_sum!(new_state, prefix, depth + NA, p)
        total[k] = partial
    end
    return sum(total)
end


"""
    dfs_record!(io, state, prefix, depth, p)

Depth-first exploration that writes one CSV row per node of the syndrome tree below `state`:
the partial syndrome history (bits `0`/`1` in measurement order), its length, its probability
`p_s`, the probability of a logical failure given it `p_fail` (optimal decoding), and the
contribution `p_s * p_fail`, which for the complete histories sums to the logical error rate.
"""
function dfs_record!(io::IO, state::AbstractMatrix, prefix::Vector{Int}, depth::Int, p::Float64)
    p_s = Float64(real(tr(state)))
    contribution = find_error_rate(state)
    p_fail = p_s == 0.0 ? 0.0 : contribution / p_s
    println(io, join(view(prefix, 1:depth) .- 1), ",", depth, ",", p_s, ",", p_fail, ",", contribution)
    depth == NA * NR && return
    for indices in Iterators.product(fill(1:2, NA)...)
        prefix[depth+1:depth+NA] .= indices
        new_state = depth == NA * (NR - 1) ?
                    cond_state_last_round(indices, state) :
                    cond_state(indices, state, p)
        dfs_record!(io, new_state, prefix, depth + NA, p)
    end
end

"""
    syndrome_tree(p)

Write the complete syndrome tree at physical error rate `p` (no pruning) to
`partial_syndromes_d<D>_r<r>_p<p>.csv`, one row per partial syndrome history of length
NA, 2 NA, ..., NA * NR (columns `syndrome, len_syndrome, p_s, p_fail, prod`).
"""
function syndrome_tree(p::Float64)
    ρ = initial()
    branches = vec(collect(Iterators.product(fill(1:2, NA)...)))
    buffers = [IOBuffer() for _ in branches]
    Threads.@threads for k in 1:length(branches)
        prefix = Vector{Int}(undef, NA * NR)
        prefix[1:NA] .= branches[k]
        dfs_record!(buffers[k], cond_state(branches[k], ρ, p), prefix, NA, p)
    end
    file = joinpath(@__DIR__, "partial_syndromes_d$(D)_r$(NR - 1)_p$(p).csv")
    open(file, "w") do io
        println(io, "syndrome,len_syndrome,p_s,p_fail,prod")
        foreach(b -> write(io, take!(b)), buffers)
    end
    println("Syndrome tree written to $file")
end


function main()
    if length(ARGS) == 2 && ARGS[1] == "tree"
        return syndrome_tree(parse(Float64, ARGS[2]))
    end
    ρ = initial()
    # Physical error rates: command-line arguments, or by default 10^-5, 10^-4, 10^-3, 10^-2.75, ..., 10^-0.75
    myrange = isempty(ARGS) ? vcat([1e-5, 1e-4], [exp10(j) for j in -3:0.25:-0.75]) : parse.(Float64, ARGS)
    data = Array{Float64, 2}(undef, length(myrange), 2)
    data[:, 1] = myrange
    for (i, p) in pairs(myrange)
        er = dfs_error_parallel(ρ, p)
        println("p = $p, error = $er")
        data[i, 2] = er
        CSV.write(joinpath(@__DIR__, "log_err_d$(D)_r$(NR - 1).csv"), Tables.table(data, header = [:p, :log_err]))
    end
end

main()
