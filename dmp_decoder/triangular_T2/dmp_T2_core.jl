# ===============================================
# 1. MODULES AND CUSTOM TYPES
# ===============================================

using LinearAlgebra, Ket

"""
    GateOp

Represents a quantum gate with the gate matrix and the indices
of the qubits it acts on.
"""
struct GateOp{T <: AbstractMatrix}
    op::T
    acts_on::Vector{Int}
end


# ===============================================
# 2. GLOBAL CONSTANTS AND CIRCUIT DEFINITION
# ===============================================

## Physical Parameters (see params.jl)
# const D = 5  # code distance
# const ND = 9  # number of data qubits
# const NA = 7  # number of ancillary qubits
# const N = ND + NA  # number of physical qubits

## Base Operators
# The CNOT gate
const CNOT = sparse([1, 2, 4, 3], [1, 2, 3, 4], [1, 1, 1, 1])
const PAULI_X = sparse([1,2],[2,1],[1,1], 2,2)

## Gate Lists for Stabilizer Extraction
# List of CNOT gates for the first layer
const CNOT_LIST1 = tuple((
    GateOp(CNOT, [i, i+ND]) for i in 1:ND-2
)...)

# List of CNOT gates for the second layer
const CNOT_LIST2 = tuple((
    GateOp(CNOT, [5, 11]),
    GateOp(CNOT, [6, 12]),
    GateOp(CNOT, [7, 13]),
    GateOp(CNOT, [8, 15]),
    GateOp(CNOT, [9, 16])
)...)

# List of CNOT gates for the third layer
const CNOT_LIST3 = tuple((
    GateOp(CNOT, [5, 10]),
    GateOp(CNOT, [6, 11]),
    GateOp(CNOT, [7, 12]),
    GateOp(CNOT, [8, 14]),
    GateOp(CNOT, [9, 15])
)...)


# ===============================================
# 3. CORE HELPER FUNCTIONS (Operators & Noise)
# ===============================================

"""
    apply_larger(op::AbstractMatrix, acts_on::Vector, nbr_of_qubits::Int)

From an operator `op`, construct an `nbr_of_qubits`-qubit operator that applies `op` to the
qubits in `acts_on`, while leaving the other qubits unaffected.

"""
function apply_larger(op::AbstractMatrix, acts_on::Vector, nbr_of_qubits::Int=N)::AbstractMatrix
    remaining_qubits = setdiff(1:nbr_of_qubits, acts_on)
    perm = invperm(vcat(acts_on, remaining_qubits))
    n = length(remaining_qubits)
    return Ket.permute_systems(kron(op, I(2^n)), perm, fill(2, nbr_of_qubits))
end


"""
    circuit_gates(state_initial::AbstractMatrix, gates::Tuple)

Applies a sequence of gates to a quantum state.

# Arguments
- `state_initial::AbstractMatrix`: The initial quantum state as a density operator.
- `gates::Vector`: A vector of gates to apply, where each gate is represented by a
vector: `[gate, i...]`, where `gate` is the gate operator, and `i...` are the indices
of the qubits it acts on.

"""
function circuit_gates(state_initial::AbstractMatrix, gates::Tuple)::AbstractMatrix
    ρ = state_initial

    # Apply the gates
    for g in gates
        op = apply_larger(g.op, g.acts_on)
        ρ = op * ρ * op'
    end

    return ρ
end


"""
    depol_multx(state::AbstractMatrix, p::Float64, acts_on::AbstractVector{Int})
    -> AbstractMatrix

Apply multiple noise channels sequentially to a quantum state. For each subset of
qubits specified in `acts_on`, the `depol` function is applied, where `noise` determines the
type of noise model (refer to `depoltot` and `depoli` for details).
"""
function depol_multx(
state::AbstractMatrix,
p::Float64,
acts_on::AbstractVector{Int}
)::AbstractMatrix
    ρ = state
    n = Int(log2(size(state)[1]))
    for qubit in acts_on
        x = apply_larger(PAULI_X, [qubit], n)
        ρ = (1-p) * ρ + p * (x * ρ * x')
    end
    return ρ
end


# ===============================================
# 4. MEASUREMENT AND PROJECTION
# ===============================================

"""
    proj_row(synd::Tuple{Vararg{Int}}) -> Vector{Int}

Given an ancilla syndrome `synd`, return the row indices of the global
`(data ⊗ ancilla)` projector that correspond to this syndrome. The function
computes the position of the non-zero element in the ancilla subspace and
maps it to all rows of the full system, covering all `2^D` data configurations.

# IMPORTANT NOTE:
The syndrome must use **1-based indexing** (i.e., outcomes 1 or 2).
"""
function proj_row(synd::Tuple{Vararg{Int}})::Vector{Int}
    # position of the non-zero element in ancilla projector of size 2^NA ⨯ 2^NA
    pos = 1 + sum((synd[k]-1)*2^(NA-k) for k in 1:NA)
    # positions of the non-zero elements in global system of size 2^(ND + NA) ⨯ 2^(ND + NA)
    return [2^NA * k + pos for k in 0:2^ND-1]
end


# ===============================================
# 5. ERROR CORRECTION ROUNDS
# ===============================================

"""
    state_postgates(state::AbstractMatrix)-> AbstractMatrix
    state_postgates(p::Float64, state::AbstractMatrix)-> AbstractMatrix

Apply a signle error correction rounf to the input density matrix.

The one-argument form applies the gates without noise.
The two-argument form applies the same circuit under local depolarising-X noise
of strength `p`, using an effective gate-noise parameter `q` and inserting
noise on control, target, and idle qubits at each stage.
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

    # Third CNOTs
    ρ = circuit_gates(
        ρ,
        CNOT_LIST3
    )

    return ρ
end

# Noisy version
function state_postgates(p::Float64, state::AbstractMatrix)::AbstractMatrix
    ρ = state  # dim = 2^ND+NA

    q = (1-sqrt(1-4*p/3))/2 # Depolarizing parameter

    # First CNOTs
    # Noise on control
    ρ = depol_multx(ρ, q, 1:7)
    # Gates
    ρ = circuit_gates(
        ρ,
        CNOT_LIST1
    )
    # Noise on control and targets
    ρ = depol_multx(ρ, q, vcat(1:7, 10:16))
    # Idle noise
    ρ = depol_multx(ρ, p, 8:9)


    # Second CNOTs
    # Noise on control
    ρ = depol_multx(ρ, q, 5:9)
    # Gates
    ρ = circuit_gates(
        ρ,
        CNOT_LIST2
    )
    # Noise on control and targets
    ρ = depol_multx(ρ, q, vcat(5:9, 11:13, 15:16))
    # Idle noise
    ρ = depol_multx(ρ, p, vcat(1:4, 10, 14))


    # Third CNOTs
    # Noise on control
    ρ = depol_multx(ρ, q, 5:9)
    # Gates
    ρ = circuit_gates(
        ρ,
        CNOT_LIST3
    )
    # Noise on control and targets
    ρ = depol_multx(ρ, q, vcat(5:12, 14:15))
    # Idle noise
    ρ = depol_multx(ρ, p, vcat(1:4, 13, 16))

    return ρ
end


"""
    cond_state(synd::NTuple{NA,Int}, state::AbstractMatrix)
    cond_state(synd::NTuple{NA,Int}, state::AbstractMatrix, p::Float64)

Return the post-measurement data state conditioned on an ancilla syndrome `synd`.
The function appends `NA` ancillas in `|0…0⟩`, performs one full round of the
CNOT-based extraction circuit, projects onto the syndrome subspace using
`proj_row(synd)`, and returns the corresponding block of the final state.

The two-argument form performs the procedure noiselessly.
The three-argument form applies preparation, gate, measurement, and idle
depolarising noise of strength `p` at the appropriate stages before projecting.
"""


function cond_state(synd::NTuple{NA, Int}, state::AbstractMatrix)::AbstractMatrix
    ancillas = sparse([1], [1], [1], 2^NA, 2^NA)  # dim = 2^NA
    # The measurement ancillas are in the state |0...0⟩, no preparation noise

    ρ = kron(state, ancillas)  # Append the ancillas  # dim = 2^ND+NA
    # The `n`-qubit state goes through one round of cnots to copy info on the ancillas
    ρ = state_postgates(ρ)  # dim = 2^ND+NA

    # Setting the state post measurement of the outcome `synd` and tracing out
    return ρ[proj_row(synd), proj_row(synd)]  # dim = 2^ND
end

function cond_state(synd::NTuple{NA, Int}, state::AbstractMatrix, p::Float64)::AbstractMatrix
    ancillas = sparse([1], [1], [1], 2^NA, 2^NA)  # dim = 2^NA

    # Reset noise, depolarise the physical qubits
    ρ = kron(depol_multx(state, p, 1:ND), depol_multx(ancillas, p, 1:NA))  # dim = 2^ND+NA
    # The `n`-qubit state goes through one round of cnots to copy info on the ancillas
    ρ = state_postgates(p, ρ)  # dim = 2^ND+NA
    # Measurement noise, the ancillas are depolarised
    ρ = depol_multx(ρ, p, ND+1:N)  # dim = 2^ND+NA
    # Circuit noise, the data are depolarised (idle)
    ρ = depol_multx(ρ, p, 1:ND)  # dim = 2^ND+NA

    # Setting the state post measurement of the outcome `synd` and tracing out
    return ρ[proj_row(synd), proj_row(synd)]  # dim = 2^ND
end


# ===============================================
# 6. HIGH-LEVEL SIMULATION ALGORITHMS
# ===============================================

"""
    total_cond_state(synd::Tuple{Int}, p::Float64)

Given a full syndrome history `synd` arising from several rounds of stabiliser
extraction, return the final conditioned data state. The function initialises
the `ND`-qubit state in `|0…0⟩⟨0…0|`, then iteratively applies
`cond_state` to each block of `NA` syndrome bits for all but the last round,
and finally applies the noiseless `cond_state` to the last `NA` outcomes.

The argument `p` specifies the depolarising noise strength used in all
intermediate rounds.
"""
function total_cond_state(synd::Tuple{Vararg{Int}}, p::Float64)::AbstractMatrix
    nr = div(length(synd), NA)
    #Prepare an `ND`-qubit quantum state ``|0...0⟩⟨0...0|``.
    ρ = sparse([1], [1], [1], 2^ND, 2^ND)  # dim = 2^ND

    for i in 0:nr-2
        partial_synd = synd[i * NA + 1 : (i + 1) * NA]
        ρ = cond_state(partial_synd, ρ, p) # dim = 2^ND
    end

    return cond_state(synd[end - (NA - 1):end], ρ)
end

"""
    synd_prob(synd::Tuple{Int}, p::Float64)

Compute the probability `p_s` of obtaining the full syndrome history `synd`
under depolarising noise of strength `p`, together with the conditional logical
failure probability `p_fail`. The function evaluates the conditioned state
`ρ = total_cond_state(synd, p)`, sets `p_s = tr(ρ)`, and computes
`p_fail = 1 − max(diag(ρ)) / p_s` when `p_s > 0`, or `0` otherwise.

Returns `(p_s, p_fail)`.
"""
function synd_prob(synd::Tuple{Vararg{Int}}, p::Float64)::Tuple{Float64, Float64}
    # Input validation for syndrome length
    if length(synd) % NA != 0 || length(synd) == NA
        throw(ArgumentError(
            "The length of the syndrome history `synd` ($(length(synd))) must be
            a multiple of the number of ancilla qubits `NA` ($NA), and at least
            `1 + 1` rounds.")
            )
    end
    u = unique(synd)
    if !(all(x -> x in (1, 2), u) && !isempty(u))
        throw(ArgumentError(
            "The syndrome history `synd` must be made of `1` and `2`.
            Here, it contains $u.")
            )
    end

    ρ = total_cond_state(synd, p)  # dim = 2^ND

    p_s = tr(ρ)
    p_fail = p_s == 0.0 ? 0.0 : 1 - maximum(diag(ρ)) / p_s

    return p_s, p_fail
end


"""
    find_error_rate(ρ::AbstractMatrix) -> Float64

Compute the (unnormalised) logical error contribution of a density matrix `ρ`.
"""
function find_error_rate(ρ::AbstractMatrix)::Float64
    return tr(ρ) - maximum(diag(ρ))
end


"""
    dfs_error_sum!(state, prefix, depth, p, nr; cutoff = 0.0)

Recursive depth-first computation of the logical error rate below a node of the syndrome tree.

# Arguments
- `state`: current conditional (unnormalised) data state.
- `prefix`: vector recording the measurement outcomes along the current branch.
- `depth`: current recursion depth (number of syndrome bits already fixed).
- `p`: physical error probability.
- `nr`: number of tree levels (noisy rounds + final readout).
- `cutoff`: branches with probability `p_s ≤ cutoff` are pruned (default 0: no pruning).

# Returns
`(err, pruned_mass, pruned_count)`: the contribution `Σ p_s p_fail` of the complete syndrome
histories that were explored (a lower bound on the logical error rate), the total probability
of the pruned branches (lower bound + pruned mass is an upper bound), and the number of
complete syndrome histories that were pruned.
"""
function dfs_error_sum!(
    state::AbstractMatrix,
    prefix::Vector{Int},
    depth::Int,
    p::Float64,
    nr::Int;
    cutoff::Float64 = 0.0
)::Tuple{Float64, Float64, Int}
    p_s = tr(state)
    p_fail = p_s == 0.0 ? 0.0 : 1 - maximum(diag(state)) / p_s

    # --- Terminal branch (leaf node)
    if depth == NA * nr
        return (p_s * p_fail, 0.0, 0)

    # --- Pruning condition
    elseif p_s ≤ cutoff
        return (0.0, p_s, 2^(NA * nr - depth))

    # --- Internal node: recurse on all possible measurement outcomes
    else
        total_err = 0.0
        total_ps  = 0.0
        total_cnt = 0

        for indices in Iterators.product(fill(1:2, NA)...)
            prefix[depth + 1 : depth + NA] .= indices

            new_state = depth == NA * (nr - 1) ?
                        cond_state(indices, state) :
                        cond_state(indices, state, p)

            new_err, new_ps, new_cnt = dfs_error_sum!(
                new_state,
                prefix,
                depth + NA,
                p,
                nr;
                cutoff = cutoff
            )

            total_err += new_err
            total_ps  += new_ps
            total_cnt += new_cnt
        end

        return (total_err, total_ps, total_cnt)
    end
end

"""
    f(i, p, cutoff, nr)

Explore one branch of the syndrome tree, fixed by the outcomes `i` of the first two rounds
(a tuple of `2 NA` values in `1:2`), and return `(err, pruned_mass, pruned_count)` as
`dfs_error_sum!`. Needs the global `states_first_layer` (the conditional states after the
first round, see `run_T2.jl`). Summing over all `2^(2 NA)` branches gives the bounds on the
logical error rate.
"""
function f(
    i::Tuple,
    p::Float64,
    cutoff::Float64,
    nr::Int
)::Tuple{Float64, Float64, Int}
    i1 = i[1:NA]
    i2 = i[NA + 1:2 * NA]

    prefix = zeros(Int, NA * nr)
    prefix[1:NA] .= i1
    prefix[NA+1:2*NA] .= i2

    s1 = states_first_layer[i1]
    new_state = cond_state(i2, s1, p)

    p_s = tr(new_state)

    if p_s ≤ cutoff
        partial = (0.0, p_s, 2^(NA * nr - 2 * NA))
    else
        partial = dfs_error_sum!(
            new_state,  # current conditional state
            prefix,  # current outcome
            2 * NA,  # next recursion depth
            p,
            nr,
            cutoff=cutoff
        )
    end
    return partial
end
