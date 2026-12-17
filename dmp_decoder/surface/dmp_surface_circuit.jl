# DMP for the d = 3 rotated surface code with the circuit-level noise of the notebook
# surface_code_circuit_level.ipynb (`add_circuit_level_noise`): DEPOLARIZE1(p) after every
# reset and H, before every measurement, and on every qubit idle during a moment;
# DEPOLARIZE2(p) after every CNOT (section 2, "Noise model").

# ===============================================
# 1. MODULES AND CUSTOM TYPES
# ===============================================

using LinearAlgebra, SparseArrays

"""
    GateOp

Represents a quantum gate with the gate matrix and the indices
of the qubits it acts on.
"""
struct GateOp{T <: AbstractMatrix}
    op::T
    acts_on::Vector{Int}
end

# All density matrices are real general sparse matrices
const SpMat = SparseMatrixCSC{Float64, Int}


# ===============================================
# 2. GLOBAL CONSTANTS AND CIRCUIT DEFINITION
# ===============================================

## Physical Parameters (see params_surface.jl)
# const D = 3  # code distance
# const ND = 9  # number of data qubits
# const NA = 8  # number of measure qubits
# const N = ND + NA  # number of physical qubits
# const NCHECKS = 4  # checks reconstructed by the final readout

## Reference circuit
# add_circuit_level_noise(stim.Circuit.generated("surface_code:rotated_memory_{z,x}",
#     distance=3, rounds=r).flattened(), p), with add_circuit_level_noise from the notebook
# surface_code_circuit_level.ipynb: MR is split into M, TICK, R, then
#   - R, RX, H: DEPOLARIZE1(p) on their targets after the gate;
#   - M, MX: DEPOLARIZE1(p) on their targets before the measurement;
#   - CX: DEPOLARIZE2(p) on each pair after the gate;
#   - TICK: DEPOLARIZE1(p) on every qubit not acted on since the previous TICK (idling).
#
## Noise model: moments of one noisy round (Z-memory, DEP1/DEP2 = DEPOLARIZE1/2(p))
#   moment      data                    X-type measure    Z-type measure
#   reset       R + DEP1 (round 1),     R + DEP1          R + DEP1
#               idle DEP1 (later)
#   H           idle DEP1               H + DEP1          idle DEP1
#   CX 1..4     DEP2 on the 6 CNOT pairs, idle DEP1 on the other 5 qubits of the layer
#   H           idle DEP1               H + DEP1          idle DEP1
#   M           idle DEP1               DEP1 + M          DEP1 + M
# then, after the last round, DEP1 + M on the data (the same moment as the last reset of
# the measure qubits, so no idle noise there). Unused Stim qubits (0, 4, 6, 7, 20-24) also
# get idle noise in the notebook's circuit; they are never acted on and are left out here.
# In the simulation, the reset/H noise on the measure qubits is in `ancilla_state`, the
# reset/H noise on the data at the start of `state_postgates` (the round-1 data reset is
# `initial_state`, noiseless, so that every round starts with two DEP1 on the data), the
# H/M noise after the CNOTs at the end of `state_postgates`, and the final DEP1 + M in
# `find_error_rate`.
#
## Round convention
# r = number of noisy extraction rounds (Stim's `rounds`); nr = r + 1 = number of tree
# levels. Levels 1..nr-1 carry the NA measure-qubit outcomes of a noisy round; level nr is
# the final data readout and carries only the NCHECKS checks of the readout type.
#
## Qubit map Stim -> Julia
# data     1  3  5  8 10 12 15 17 19  ->   1  2  3  4  5  6  7  8  9
# measure  2  9 11 13 14 16 18 25     ->  10 11 12 13 14 15 16 17
# Qubit 1 is the most significant bit of a basis index, so that the measure
# qubits are the NA least significant bits (kron(data, measure)).

## Base Operators
# The CNOT gate, GateOp(CNOT, [control, target])
const CNOT = sparse([1, 2, 4, 3], [1, 2, 3, 4], [1.0, 1.0, 1.0, 1.0])
const PAULI_X = sparse([1, 2], [2, 1], [1.0, 1.0], 2, 2)
const PAULI_Z = sparse([1, 2], [1, 2], [1.0, -1.0], 2, 2)
const HADAMARD = sparse([1, 2, 1, 2], [1, 1, 2, 2], [1.0, 1.0, 1.0, -1.0] ./ sqrt(2), 2, 2)

## Measure qubits
# X-type measure qubits, they get H before and after the CNOTs (Stim 2 11 16 25)
const H_LIST = [10, 12, 15, 17]
# Z-type measure qubits (Stim 9 13 14 18)
const Z_ANCILLAS = [11, 13, 14, 16]

## Gate Lists for Stabilizer Extraction
# List of CNOT gates for the first layer (Stim CX 2 3 16 17 11 12 15 14 10 9 19 18)
const CNOT_LIST1 = tuple((
    GateOp(CNOT, [10, 2]),
    GateOp(CNOT, [15, 8]),
    GateOp(CNOT, [12, 6]),
    GateOp(CNOT, [7, 14]),
    GateOp(CNOT, [5, 11]),
    GateOp(CNOT, [9, 16])
)...)

# List of CNOT gates for the second layer (Stim CX 2 1 16 15 11 10 8 14 3 9 12 18)
const CNOT_LIST2 = tuple((
    GateOp(CNOT, [10, 1]),
    GateOp(CNOT, [15, 7]),
    GateOp(CNOT, [12, 5]),
    GateOp(CNOT, [4, 14]),
    GateOp(CNOT, [2, 11]),
    GateOp(CNOT, [6, 16])
)...)

# List of CNOT gates for the third layer (Stim CX 16 10 11 5 25 19 8 9 17 18 12 13)
const CNOT_LIST3 = tuple((
    GateOp(CNOT, [15, 5]),
    GateOp(CNOT, [12, 3]),
    GateOp(CNOT, [17, 9]),
    GateOp(CNOT, [4, 11]),
    GateOp(CNOT, [8, 16]),
    GateOp(CNOT, [6, 13])
)...)

# List of CNOT gates for the fourth layer (Stim CX 16 8 11 3 25 17 1 9 10 18 5 13)
const CNOT_LIST4 = tuple((
    GateOp(CNOT, [15, 4]),
    GateOp(CNOT, [12, 2]),
    GateOp(CNOT, [17, 8]),
    GateOp(CNOT, [1, 11]),
    GateOp(CNOT, [5, 16]),
    GateOp(CNOT, [3, 13])
)...)

## Checks and logical operators (data qubits, Julia numbering)
# Z-type checks, in the order of Z_ANCILLAS (Stim 9:{1,3,8,10} 13:{5,12} 14:{8,15} 18:{10,12,17,19})
const Z_CHECKS = ([1, 2, 4, 5], [3, 6], [4, 7], [5, 6, 8, 9])
# X-type checks, in the order of H_LIST (Stim 2:{1,3} 11:{3,5,10,12} 16:{8,10,15,17} 25:{17,19})
const X_CHECKS = ([1, 2], [2, 3, 5, 6], [4, 5, 7, 8], [8, 9])
# Z_L on Stim data 1 3 5
const Z_LOGICAL = [1, 2, 3]
# X_L on Stim data 1 8 15
const X_LOGICAL = [1, 4, 7]

## Experiments
# The Z-memory is simulated as written. The X-memory is simulated in the frame
# conjugated by H on all N qubits, which is exact (same outcome statistics) and
# keeps the data in the Z basis: |+> -> |0>, Z_ERROR -> X_ERROR, MX -> M,
# CNOT(c, t) -> CNOT(t, c), DEPOLARIZE1/2 unchanged (they commute with H). The
# measure qubits are read in Z in both frames, so in the X-memory frame the H
# gates act on the Z-type measure qubits (R -> R H, M -> H M, and the two H of
# the X-type ones cancel through their DEPOLARIZE1). Since every measure qubit
# gets DEPOLARIZE1 in the H moments (after H or idle), the noise is the same in
# both frames. Without the frame change, round 1 of the X-memory would hold
# |+>^9 ⊗ (measure qubits), i.e. ~2^30 nonzeros.
reverse_cnots(gates::Tuple) = tuple((GateOp(g.op, reverse(g.acts_on)) for g in gates)...)

const CNOT_LAYERS_Z = (CNOT_LIST1, CNOT_LIST2, CNOT_LIST3, CNOT_LIST4)
const CNOT_LAYERS_X = map(reverse_cnots, CNOT_LAYERS_Z)

function check_experiment(b::Symbol)
    b in (:z, :x) || throw(ArgumentError("The experiment `b` must be :z or :x, got $b."))
    return b
end

# CNOT layers in the simulation frame
cnot_layers(b::Symbol) = check_experiment(b) === :z ? CNOT_LAYERS_Z : CNOT_LAYERS_X
# Measure qubits that get H in the simulation frame
frame_h_list(b::Symbol) = check_experiment(b) === :z ? H_LIST : Z_ANCILLAS
# Checks and logical read out by the final data measurement
readout_checks(b::Symbol) = check_experiment(b) === :z ? Z_CHECKS : X_CHECKS
readout_logical(b::Symbol) = check_experiment(b) === :z ? Z_LOGICAL : X_LOGICAL
# Measure qubits whose round-1 outcomes are uniformly random
gauge_ancillas(b::Symbol) = check_experiment(b) === :z ? H_LIST : Z_ANCILLAS

# Qubits idle during a CNOT layer (5 of the N = 17), which get idle DEPOLARIZE1
idle_qubits(layer::Tuple)::Vector{Int} = setdiff(1:N, (q for g in layer for q in g.acts_on))

# Number of round-1 outcomes identified by the first-round symmetry
const SYMMETRY_FACTOR = 2^length(H_LIST)


# ===============================================
# 3. CORE HELPER FUNCTIONS (Operators & Noise)
# ===============================================

const OP_CACHE = Dict{Any, Any}()
const OP_CACHE_LOCK = ReentrantLock()

"""
    memoise(compute::Function, key)

Return the value cached under `key`, computing it with `compute()` on the first call.
"""
memoise(compute::Function, key) = lock(OP_CACHE_LOCK) do
    get!(compute, OP_CACHE, key)
end

nbr_of_qubits(ρ::AbstractMatrix)::Int = trailing_zeros(size(ρ, 1))

"""
    apply_larger(op::AbstractMatrix, acts_on::Vector, nbr_of_qubits::Int = N)

Memoised version of `apply_larger`.

From an operator `op`, construct an `nbr_of_qubits`-qubit operator that applies `op` to the
qubits in `acts_on`, while leaving the other qubits unaffected. The enlarged operator is
computed once for each unique combination of `(op, acts_on, nbr_of_qubits)` and then
retrieved from a cache on subsequent calls.
"""
function apply_larger(op::AbstractMatrix, acts_on::Vector, nbr_of_qubits::Int=N)::SpMat
    return memoise((:apply_larger, objectid(op), Tuple(acts_on), nbr_of_qubits)) do
        remaining_qubits = setdiff(1:nbr_of_qubits, acts_on)
        q = qubit_order_index(vcat(acts_on, remaining_qubits), nbr_of_qubits)
        n = length(remaining_qubits)
        SpMat(kron(op, I(2^n))[q, q])
    end
end

"""
    qubit_order_index(order::Vector{Int}, n::Int) -> Vector{Int}

Index permutation `q` that moves qubit `j` of an `n`-qubit operator `X` to qubit `order[j]`
of `X[q, q]` (qubit 1 is the most significant bit). This is the permutation of
`Ket.permute_systems(X, invperm(order), fill(2, n))`, which returns `X[q, q]`.
"""
function qubit_order_index(order::Vector{Int}, n::Int)::Vector{Int}
    q = Vector{Int}(undef, 2^n)
    for y in 0:2^n-1
        x = 0
        for (j, qubit) in enumerate(order)
            x |= ((y >> (n - qubit)) & 1) << (n - j)
        end
        q[y + 1] = x + 1
    end
    return q
end

"""
    perm_of(U::SpMat) -> Vector{Int}

For a permutation matrix `U`, return the index vector `q` such that `U * ρ * U' == ρ[q, q]`.
"""
function perm_of(U::SpMat)::Vector{Int}
    @assert nnz(U) == size(U, 1) && U.colptr == 1:size(U, 2)+1 && all(==(1.0), nonzeros(U))
    return invperm(rowvals(U))
end

# Enlarged X_j as an index permutation, and enlarged Z_j as a diagonal (both memoised)
pauli_x_perm(qubit::Int, n::Int)::Vector{Int} =
    memoise(() -> perm_of(apply_larger(PAULI_X, [qubit], n)), (:x_perm, qubit, n))
pauli_z_diag(qubit::Int, n::Int)::Vector{Float64} =
    memoise(() -> Vector(diag(apply_larger(PAULI_Z, [qubit], n))), (:z_diag, qubit, n))

"""
    gates_perm(gates::Tuple, n::Int) -> Vector{Int}

Index permutation of the product of the permutation gates in `gates` (memoised).
"""
function gates_perm(gates::Tuple, n::Int)::Vector{Int}
    key = (:gates_perm, map(g -> (objectid(g.op), Tuple(g.acts_on)), gates), n)
    return memoise(key) do
        q = collect(1:2^n)
        for g in gates
            q = q[perm_of(apply_larger(g.op, g.acts_on, n))]
        end
        q
    end
end


"""
    hadamard_gates(state::SpMat, acts_on) -> SpMat

Apply H to each qubit in `acts_on`.
"""
function hadamard_gates(state::SpMat, acts_on::AbstractVector{Int})::SpMat
    ρ = state
    n = nbr_of_qubits(ρ)
    for qubit in acts_on
        h = apply_larger(HADAMARD, [qubit], n)
        ρ = h * ρ * h  # H is real and symmetric
    end
    return dropzeros!(ρ)
end


"""
    dephase(state::SpMat, qubit::Int) -> SpMat

Return `ρ + Z ρ Z` on `qubit`: the entries whose row and column agree on `qubit` are
doubled, the others cancel exactly and are dropped.
"""
function dephase(state::SpMat, qubit::Int)::SpMat
    z = pauli_z_diag(qubit, nbr_of_qubits(state))
    rows = rowvals(state)
    vals = nonzeros(state)
    m = size(state, 2)

    colptr = Vector{Int}(undef, m + 1)
    rowval = Vector{Int}(undef, nnz(state))
    nzval = Vector{Float64}(undef, nnz(state))
    colptr[1] = 1
    k = 0
    for c in 1:m
        for idx in nzrange(state, c)
            r = rows[idx]
            if z[r] == z[c]
                k += 1
                rowval[k] = r
                nzval[k] = 2 * vals[idx]
            end
        end
        colptr[c + 1] = k + 1
    end
    resize!(rowval, k)
    resize!(nzval, k)
    return SparseMatrixCSC(m, m, colptr, rowval, nzval)
end


"""
    pauli_sum(state::SpMat, qubit::Int) -> SpMat

Return `S_j(ρ) = ρ + X ρ X + Y ρ Y + Z ρ Z` on qubit `j`, with `Y ρ Y = X (Z ρ Z) X`
so that everything stays real: `S_j(ρ) = T + X T X` with `T = ρ + Z ρ Z`.
"""
function pauli_sum(state::SpMat, qubit::Int)::SpMat
    T = dephase(state, qubit)
    q = pauli_x_perm(qubit, nbr_of_qubits(state))
    return T + permute(T, q, q)
end


"""
    depolarize1(state::SpMat, p::Float64, acts_on::AbstractVector{Int}) -> SpMat

Apply DEPOLARIZE1(p), `ρ -> (1-p) ρ + (p/3)(X ρ X + Y ρ Y + Z ρ Z)`, to each qubit in `acts_on`.
"""
function depolarize1(state::SpMat, p::Float64, acts_on::AbstractVector{Int})::SpMat
    ρ = state
    for qubit in acts_on
        S = pauli_sum(ρ, qubit)
        # (1-p) ρ + (p/3) (S - ρ)
        ρ = (1 - 4p/3) .* ρ .+ (p/3) .* S
    end
    return ρ
end


# ===============================================
# 3b. OFFSET REPRESENTATION (inside a round)
# ===============================================
#
# A density matrix ρ on n qubits is stored by offsets: for a 0-based basis index r, the
# entry ρ[r, r ⊻ δ] is `vals[k][r + 1]`, with `offs[k] = δ`. With m the bit of qubit j:
#   - X_j ρ X_j: same offset, the vector is read at r ⊻ m;
#   - Z_j ρ Z_j: sign (-1)^(δ_j), it only depends on the offset;
#   - a CNOT layer, a linear involution q of the basis: offset δ -> q(δ), vector v -> v[q];
#   - H_j mixes the offsets δ and δ ⊻ m.
# So the Pauli channels act on each offset vector separately and in place. After the
# CNOT layers, nothing mixes offsets except the final H gates, and only the offsets that
# vanish on the measure qubits reach the post-measurement blocks: the others are dropped,
# and each final H directly produces the part that is diagonal on its qubit.

"""
    OffsetState

Density matrix on `n` qubits by offsets: `vals[k][r + 1] = ρ[r + 1, (r ⊻ offs[k]) + 1]`.
"""
mutable struct OffsetState
    n::Int
    offs::Vector{Int}
    vals::Vector{Vector{Float64}}
end

qubit_mask(qubit::Int, n::Int)::Int = 1 << (n - qubit)

# Insert a 0 at the bit `m` of `x` (to enumerate the indices with that bit clear)
insert_zero(x::Int, m::Int)::Int = ((x & ~(m - 1)) << 1) | (x & (m - 1))

function LinearAlgebra.tr(σ::OffsetState)::Float64
    k = findfirst(==(0), σ.offs)
    return k === nothing ? 0.0 : sum(σ.vals[k])
end


"""
    offset_state(ρ::SpMat) -> OffsetState

Offset representation of `ρ` (new vectors, `ρ` is not modified).
"""
function offset_state(ρ::SpMat)::OffsetState
    n = nbr_of_qubits(ρ)
    index = Dict{Int, Int}()
    offs = Int[]
    vals = Vector{Float64}[]
    rows = rowvals(ρ)
    nz = nonzeros(ρ)
    for c in 1:size(ρ, 2), idx in nzrange(ρ, c)
        r = rows[idx]
        k = get!(index, (r - 1) ⊻ (c - 1)) do
            push!(offs, (r - 1) ⊻ (c - 1))
            push!(vals, zeros(2^n))
            length(offs)
        end
        vals[k][r] = nz[idx]
    end
    return OffsetState(n, offs, vals)
end


"""
    kron_offsets(ρ1::OffsetState, ρ2::OffsetState) -> OffsetState

Offset representation of `kron(ρ1, ρ2)`: offset `(δ1 << n2) | δ2`, vector `kron(v1, v2)`.
"""
function kron_offsets(ρ1::OffsetState, ρ2::OffsetState)::OffsetState
    pairs = [(k1, k2) for k1 in eachindex(ρ1.offs) for k2 in eachindex(ρ2.offs)]
    offs = [(ρ1.offs[k1] << ρ2.n) | ρ2.offs[k2] for (k1, k2) in pairs]
    vals = Vector{Vector{Float64}}(undef, length(pairs))
    Threads.@threads for i in eachindex(pairs)
        k1, k2 = pairs[i]
        vals[i] = kron(ρ1.vals[k1], ρ2.vals[k2])
    end
    return OffsetState(ρ1.n + ρ2.n, offs, vals)
end


"""
    depol_multx!(σ::OffsetState, p::Float64, acts_on) -> OffsetState

X_ERROR(p), `ρ -> (1-p) ρ + p X ρ X`, on each qubit in `acts_on`, in place.
"""
function depol_multx!(σ::OffsetState, p::Float64, acts_on::AbstractVector{Int})::OffsetState
    n = σ.n
    Threads.@threads for k in eachindex(σ.vals)
        v = σ.vals[k]
        for qubit in acts_on
            m = qubit_mask(qubit, n)
            @inbounds for t in 0:2^(n-1)-1
                r0 = insert_zero(t, m) + 1
                r1 = r0 + m
                x, y = v[r0], v[r1]
                v[r0] = (1 - p) * x + p * y
                v[r1] = (1 - p) * y + p * x
            end
        end
    end
    return σ
end


"""
    depolarize1!(σ::OffsetState, p::Float64, acts_on) -> OffsetState

DEPOLARIZE1(p) on each qubit in `acts_on`, in place: `(1-4p/3) ρ + (p/3) S_j(ρ)`, where
`S_j(ρ) = 2 (ρ + X ρ X)` on the offsets with δ_j = 0 and vanishes on the others.
"""
function depolarize1!(σ::OffsetState, p::Float64, acts_on::AbstractVector{Int})::OffsetState
    n = σ.n
    Threads.@threads for k in eachindex(σ.vals)
        v = σ.vals[k]
        δ = σ.offs[k]
        for qubit in acts_on
            m = qubit_mask(qubit, n)
            if δ & m != 0
                v .*= (1 - 4p/3)
                continue
            end
            @inbounds for t in 0:2^(n-1)-1
                r0 = insert_zero(t, m) + 1
                r1 = r0 + m
                x, y = v[r0], v[r1]
                s = 2x + 2y
                v[r0] = (1 - 4p/3) * x + (p/3) * s
                v[r1] = (1 - 4p/3) * y + (p/3) * s
            end
        end
    end
    return σ
end


"""
    depolarize2!(σ::OffsetState, p::Float64, pairs) -> OffsetState

DEPOLARIZE2(p) on each pair `(a, b)` of `pairs`, in place: `(1-16p/15) ρ + (p/15) S`,
where `S = S_b(S_a(ρ))` is 4 times the sum over the X-type Paulis of (a, b) on the offsets
with δ_a = δ_b = 0, and vanishes on the others.
"""
function depolarize2!(σ::OffsetState, p::Float64, pairs::Vector{Tuple{Int, Int}})::OffsetState
    n = σ.n
    Threads.@threads for k in eachindex(σ.vals)
        v = σ.vals[k]
        δ = σ.offs[k]
        for (a, b) in pairs
            ma, mb = qubit_mask(a, n), qubit_mask(b, n)
            if δ & (ma | mb) != 0
                v .*= (1 - 16p/15)
                continue
            end
            lo, hi = minmax(ma, mb)
            @inbounds for t in 0:2^(n-2)-1
                r0 = insert_zero(insert_zero(t, lo), hi) + 1
                r1, r2, r3 = r0 + ma, r0 + mb, r0 + ma + mb
                v0, v1, v2, v3 = v[r0], v[r1], v[r2], v[r3]
                s = 4 * ((v0 + v1) + (v2 + v3))
                v[r0] = (1 - 16p/15) * v0 + (p/15) * s
                v[r1] = (1 - 16p/15) * v1 + (p/15) * s
                v[r2] = (1 - 16p/15) * v2 + (p/15) * s
                v[r3] = (1 - 16p/15) * v3 + (p/15) * s
            end
        end
    end
    return σ
end


"""
    linear_involution(gates::Tuple, n::Int) -> Vector{Int}

`gates_perm(gates, n)`, after checking that it is a linear involution of the basis
(true for a layer of CNOTs on disjoint qubits), as needed by `circuit_gates!` (memoised).
"""
function linear_involution(gates::Tuple, n::Int)::Vector{Int}
    key = (:linear_involution, map(g -> (objectid(g.op), Tuple(g.acts_on)), gates), n)
    return memoise(key) do
        q = gates_perm(gates, n)
        image(x) = q[x + 1] - 1
        @assert all(q[q[i]] == i for i in eachindex(q)) "the gate layer is not an involution"
        @assert all(image(x) == reduce(xor, (image(1 << j) for j in 0:n-1 if (x >> j) & 1 == 1); init = 0)
                    for x in 0:2^n-1) "the gate layer is not linear"
        q
    end
end


"""
    circuit_gates!(σ::OffsetState, gates::Tuple) -> OffsetState

Apply a layer of permutation gates in place: `ρ -> ρ[q, q]` gives the offset `q(δ)` and the
vector `v[q]`, a product of swaps since `q` is an involution.
"""
function circuit_gates!(σ::OffsetState, gates::Tuple)::OffsetState
    q = linear_involution(gates, σ.n)
    σ.offs .= q[σ.offs .+ 1] .- 1
    Threads.@threads for k in eachindex(σ.vals)
        v = σ.vals[k]
        @inbounds for i in eachindex(v)
            j = q[i]
            if j > i
                v[i], v[j] = v[j], v[i]
            end
        end
    end
    return σ
end


"""
    drop_offsets!(σ::OffsetState, qubits) -> OffsetState

Keep only the offsets that vanish on `qubits`.
"""
function drop_offsets!(σ::OffsetState, qubits::AbstractVector{Int})::OffsetState
    mask = reduce(|, (qubit_mask(q, σ.n) for q in qubits); init = 0)
    keep = findall(δ -> δ & mask == 0, σ.offs)
    σ.offs = σ.offs[keep]
    σ.vals = σ.vals[keep]
    return σ
end


"""
    hadamard_diag!(σ::OffsetState, qubit::Int) -> OffsetState

Apply H to `qubit` and keep only the offsets with δ_j = 0 (the part diagonal on `qubit`).
With a, d the entries of offset δ (δ_j = 0) at rows r, r ⊻ m and b, c those of offset
δ ⊻ m, `H M H` gives ((a + c) + (b + d)) / 2 and ((a - c) - (b - d)) / 2.
"""
function hadamard_diag!(σ::OffsetState, qubit::Int)::OffsetState
    n = σ.n
    m = qubit_mask(qubit, n)
    index = Dict(δ => k for (k, δ) in enumerate(σ.offs))

    # (output offset, vector of δ0 or nothing, vector of δ0 ⊻ m or nothing)
    jobs = Tuple{Int, Union{Nothing, Vector{Float64}}, Union{Nothing, Vector{Float64}}}[]
    for (k, δ) in enumerate(σ.offs)
        if δ & m == 0
            k1 = get(index, δ | m, 0)
            push!(jobs, (δ, σ.vals[k], k1 == 0 ? nothing : σ.vals[k1]))
        elseif !haskey(index, δ & ~m)
            push!(jobs, (δ & ~m, nothing, σ.vals[k]))
        end
    end

    vals = Vector{Vector{Float64}}(undef, length(jobs))
    Threads.@threads for i in eachindex(jobs)
        _, v0, v1 = jobs[i]
        out = v0 === nothing ? v1 : v0  # written in place
        hadamard_diag_kernel!(out, v0, v1, n, m)
        vals[i] = out
    end

    σ.offs = [job[1] for job in jobs]
    σ.vals = vals
    return σ
end

# Entries at rows r0, r1 of an offset vector, or zeros for a missing offset
entry_pair(v::Nothing, r0::Int, r1::Int) = (0.0, 0.0)
entry_pair(v::Vector{Float64}, r0::Int, r1::Int) = @inbounds (v[r0], v[r1])

function hadamard_diag_kernel!(out::Vector{Float64}, v0, v1, n::Int, m::Int)
    @inbounds for t in 0:2^(n-1)-1
        r0 = insert_zero(t, m) + 1
        r1 = r0 + m
        a, d = entry_pair(v0, r0, r1)
        b, c = entry_pair(v1, r0, r1)
        out[r0] = ((a + c) + (b + d)) / 2
        out[r1] = ((a - c) - (b - d)) / 2
    end
    return out
end


# ===============================================
# 4. MEASUREMENT AND PROJECTION
# ===============================================

"""
    outcome_tuple(a::Int) -> NTuple{NA, Int}

Measure-qubit outcome `a` (0 ≤ a < 2^NA, qubit `ND + 1` is the most significant bit)
as a syndrome tuple with **1-based** outcomes (1 or 2).
"""
outcome_tuple(a::Int)::NTuple{NA, Int} = ntuple(k -> ((a >> (NA - k)) & 1) + 1, NA)

"""
    outcome_index(synd::NTuple{NA, Int}) -> Int

Inverse of `outcome_tuple`.
"""
outcome_index(synd::NTuple{NA, Int})::Int = sum((synd[k] - 1) << (NA - k) for k in 1:NA)


"""
    split_outcomes(σ::OffsetState) -> Vector{SpMat}

Split the output of `state_postgates` (dim 2^N) into the 2^NA unnormalised post-measurement
data states (dim 2^ND), one per measure-qubit outcome `a`. All offsets vanish on the measure
qubits: the entry `r = (d, a)` of offset `δ = (δ_d, 0)` goes to block `a + 1` at row `d`,
column `d ⊻ δ_d`. Exact zeros are not stored.
"""
function split_outcomes(σ::OffsetState)::Vector{SpMat}
    dimd = 2^ND
    mask = 2^NA - 1
    I = [Int[] for _ in 1:2^NA]
    J = [Int[] for _ in 1:2^NA]
    V = [Float64[] for _ in 1:2^NA]

    for (δ, v) in zip(σ.offs, σ.vals)
        @assert δ & mask == 0 "offset $δ is not diagonal on the measure qubits"
        δd = δ >> NA
        for r in 0:2^N-1
            x = v[r + 1]
            iszero(x) && continue
            a = r & mask
            d = r >> NA
            push!(I[a + 1], d + 1)
            push!(J[a + 1], (d ⊻ δd) + 1)
            push!(V[a + 1], x)
        end
    end

    return [sparse(I[a], J[a], V[a], dimd, dimd) for a in 1:2^NA]
end


"""
    branch_outcomes(depth::Int, b::Symbol, use_symmetry::Bool) -> Vector{Int}

Measure-qubit outcomes to branch on at `depth`. With `use_symmetry`, in round 1
(`depth == 0`) only the outcomes where the `gauge_ancillas(b)` read 0 are kept: the
others are uniformly random and only relabel later outcomes, so each kept branch
stands for `SYMMETRY_FACTOR` branches. This holds for any Pauli noise, here too: the
initial data state is diagonal, hence invariant under a Z-type data Pauli, which commutes
with the noise channels and the final readout and flips the round-1 outcomes of the
gauge checks it anticommutes with (together with the same checks in later rounds).
"""
function branch_outcomes(depth::Int, b::Symbol, use_symmetry::Bool)::Vector{Int}
    if use_symmetry && depth == 0
        mask = sum(1 << (N - q) for q in gauge_ancillas(b))
        return [a for a in 0:2^NA-1 if a & mask == 0]
    end
    return collect(0:2^NA-1)
end

symmetry_weight(depth::Int, use_symmetry::Bool)::Int =
    (use_symmetry && depth == 0) ? SYMMETRY_FACTOR : 1


# ===============================================
# 5. ERROR CORRECTION ROUNDS
# ===============================================

"""
    initial_state(p::Float64) -> SpMat

Data reset (round 1 only), in the simulation frame: `|0…0⟩⟨0…0|` (Z-memory: R; X-memory:
RX, conjugated by H). Its DEPOLARIZE1(p) is the first of the two applied to the data at the
start of every round by `state_postgates`, so the state returned here is noiseless and
does not depend on `p`.
"""
function initial_state(p::Float64)::SpMat
    return sparse([1], [1], [1.0], 2^ND, 2^ND)
end

"""
    ancilla_state(p::Float64, b::Symbol) -> SpMat

State of the NA measure qubits at the start of the CNOT layers (memoised), the same in
every round: `|0…0⟩`, DEPOLARIZE1(p) on all of them (reset moment), H on `frame_h_list(b)`,
DEPOLARIZE1(p) on all of them (H moment: after H, or idle).
"""
function ancilla_state(p::Float64, b::Symbol)::SpMat
    return memoise((:ancilla_state, p, b)) do
        σ = sparse([1], [1], [1.0], 2^NA, 2^NA)
        σ = depolarize1(σ, p, 1:NA)
        σ = hadamard_gates(σ, frame_h_list(b) .- ND)
        depolarize1(σ, p, 1:NA)
    end
end


"""
    ancilla_offsets(p::Float64, b::Symbol) -> OffsetState

`ancilla_state(p, b)` in the offset representation (memoised, never modified).
"""
ancilla_offsets(p::Float64, b::Symbol)::OffsetState =
    memoise(() -> offset_state(ancilla_state(p, b)), (:ancilla_offsets, p, b))


"""
    state_postgates(p::Float64, state::SpMat, b::Symbol) -> OffsetState

Apply one noisy round to the data state `state` (dim 2^ND) and return the part of the
pre-measurement state σ (dim 2^N) that is diagonal on the measure qubits:
1. DEPOLARIZE1(p) twice on the data: reset moment (after R in round 1, idle in later
   rounds) and H moment (idle);
2. append the measure qubits in `|0…0⟩`, DEPOLARIZE1(p) on them (after R);
3. H on the measure qubits of `frame_h_list(b)`, DEPOLARIZE1(p) on all of them;
4. the four CNOT layers, each followed by DEPOLARIZE2(p) on its CNOT pairs and
   DEPOLARIZE1(p) on its 5 idle qubits;
5. H on `frame_h_list(b)`, DEPOLARIZE1(p) on all N qubits (after H, or idle);
6. measurement moment: DEPOLARIZE1(p) on the measure qubits (before M) and on the data
   (idle; it commutes with the measurement of the measure qubits).
Steps 2-3 act on the measure qubits only and are done on the small state `ancilla_state`.
Between steps 4 and 5 the offsets that do not vanish on the measure qubits without a final
H are dropped, and each final H keeps only the part diagonal on its qubit (section 3b):
the result has the same `split_outcomes` as the full σ, since the Pauli channels of
steps 5-6 act on each offset separately.
"""
function state_postgates(p::Float64, state::SpMat, b::Symbol)::OffsetState
    # 1. Data noise of the reset and H moments
    ρ_data = offset_state(state)  # dim = 2^ND
    for _ in 1:2
        depolarize1!(ρ_data, p, 1:ND)
    end

    # 2-3. Append the prepared measure qubits
    σ = kron_offsets(ρ_data, ancilla_offsets(p, b))  # dim = 2^ND+NA

    # 4. CNOT layers, each followed by two-qubit depolarising noise on its pairs and
    #    idle noise on the other qubits
    for layer in cnot_layers(b)
        circuit_gates!(σ, layer)
        depolarize2!(σ, p, [(g.acts_on[1], g.acts_on[2]) for g in layer])
        depolarize1!(σ, p, idle_qubits(layer))
    end

    # Only the part diagonal on the measure qubits reaches the blocks
    drop_offsets!(σ, setdiff(ND+1:N, frame_h_list(b)))

    # 5. H on the measure qubits (diagonal part), single-qubit depolarising noise on all
    for qubit in frame_h_list(b)
        hadamard_diag!(σ, qubit)
    end
    depolarize1!(σ, p, 1:N)

    # 6. Measurement noise on the measure qubits, idle noise on the data
    depolarize1!(σ, p, 1:N)

    return σ
end


# ===============================================
# 6. HIGH-LEVEL SIMULATION ALGORITHMS
# ===============================================

"""
    find_error_rate(ρ::SpMat, p::Float64, b::Symbol) -> Float64

Compute the (unnormalised) logical error contribution of the data state `ρ` at the end of
the last noisy round: DEPOLARIZE1(p) on the data (before M), which acts on the diagonal as
a flip with probability 2p/3 (X and Y), then read the diagonal (in the simulation frame,
this is the Z readout for the Z-memory and the X readout for the X-memory). Each
data bitstring gives the parities `s_final` of `readout_checks(b)` and the logical parity
`o` of `readout_logical(b)`; the result is

    sum over s_final of [ P(s_final, 0) + P(s_final, 1) - max_o P(s_final, o) ].
"""
function find_error_rate(ρ::SpMat, p::Float64, b::Symbol)::Float64
    # DEPOLARIZE1 on the data only changes the diagonal through the diagonal
    flip = 2p / 3
    probs = Vector(diag(ρ))
    for qubit in 1:ND
        q = pauli_x_perm(qubit, ND)
        probs = (1 - flip) .* probs .+ flip .* probs[q]
    end

    checks = readout_checks(b)
    logical = readout_logical(b)
    joint = zeros(2^NCHECKS, 2)  # P(s_final, o)
    for x in 0:2^ND-1
        bit(qubit) = (x >> (ND - qubit)) & 1
        s = 0
        for (k, support) in enumerate(checks)
            s |= (sum(bit, support) & 1) << (k - 1)
        end
        o = sum(bit, logical) & 1
        joint[s + 1, o + 1] += probs[x + 1]
    end

    # P(s, 0) + P(s, 1) - max_o P(s, o) = min_o P(s, o)
    return sum(min(joint[s, 1], joint[s, 2]) for s in 1:2^NCHECKS)
end


"""
    dfs_error_sum!(state, prefix, depth, p, nr, b; cutoff, use_symmetry)

Recursive depth-first computation of error probabilities.

# Arguments
- `state`: current conditional data state.
- `prefix`: vector recording the measurement outcomes along the current branch.
- `depth`: current recursion depth (number of measure-qubit outcomes in `prefix`).
- `p`: physical error probability.
- `nr`: number of tree levels, `nr = r + 1` (`r` noisy rounds, then the final readout).
- `b`: experiment, `:z` or `:x`.
- `cutoff`: threshold below which a branch is pruned.
- `use_symmetry`: branch on the round-1 outcomes of `branch_outcomes` only.

# Returns
`(error sum, pruned mass, pruned count)` of this subtree. The pruned count is the number
of full histories (`NA * (nr - 1)` outcomes plus `NCHECKS` final checks) below pruned nodes.
"""
function dfs_error_sum!(
    state::SpMat,
    prefix::Vector{Int},
    depth::Int,
    p::Float64,
    nr::Int,
    b::Symbol;
    cutoff::Float64 = 0.0,
    use_symmetry::Bool = false
)::Tuple{Float64, Float64, Int}
    p_s = tr(state)

    # --- Terminal branch (leaf node): final data readout, level nr
    if depth == NA * (nr - 1)
        return (find_error_rate(state, p, b), 0.0, 0)

    # --- Pruning condition
    elseif p_s ≤ cutoff
        return (0.0, p_s, 2^(NA * (nr - 1) + NCHECKS - depth))

    # --- Internal node: propagate once, recurse on the measurement outcomes
    else
        total_err = 0.0
        total_ps  = 0.0
        total_cnt = 0

        blocks = split_outcomes(state_postgates(p, state, b))

        for a in branch_outcomes(depth, b, use_symmetry)
            prefix[depth + 1 : depth + NA] .= outcome_tuple(a)

            new_err, new_ps, new_cnt = dfs_error_sum!(
                blocks[a + 1],
                prefix,
                depth + NA,
                p,
                nr,
                b;
                cutoff = cutoff,
                use_symmetry = use_symmetry
            )

            total_err += new_err
            total_ps  += new_ps
            total_cnt += new_cnt
        end

        w = symmetry_weight(depth, use_symmetry)
        return (w * total_err, w * total_ps, w * total_cnt)
    end
end


"""
    logical_error_rate(p, nr, b; cutoff, use_symmetry) -> (error sum, pruned mass, pruned count)

Serial DMP computation from the prepared state, with `nr = r + 1` tree levels (`nr ≥ 2`).
"""
function logical_error_rate(
    p::Float64,
    nr::Int,
    b::Symbol;
    cutoff::Float64 = 0.0,
    use_symmetry::Bool = false
)::Tuple{Float64, Float64, Int}
    nr ≥ 2 || throw(ArgumentError("Need nr ≥ 2, i.e. at least one noisy round (got nr = $nr)."))
    prefix = zeros(Int, NA * (nr - 1))
    return dfs_error_sum!(initial_state(p), prefix, 0, p, nr, b;
                          cutoff = cutoff, use_symmetry = use_symmetry)
end


## Nodes of the syndrome tree, for the distributed driver
# node = (state, prefix, depth, weight): `weight` counts the branches it stands for.
root_node(p::Float64) = (state = initial_state(p), prefix = Int[], depth = 0, weight = 1)

"""
    expand_node(node, p, nr, b; cutoff, use_symmetry) -> Vector of nodes

Propagate `node` by one noisy round and return its children (the round-1 children
carry the weight `SYMMETRY_FACTOR` with `use_symmetry`). Leaves and pruned nodes are
returned unchanged.
"""
function expand_node(
    node::NamedTuple,
    p::Float64,
    nr::Int,
    b::Symbol;
    cutoff::Float64 = 0.0,
    use_symmetry::Bool = false
)::Vector
    if node.depth == NA * (nr - 1) || tr(node.state) ≤ cutoff
        return [node]
    end

    blocks = split_outcomes(state_postgates(p, node.state, b))
    w = node.weight * symmetry_weight(node.depth, use_symmetry)
    return [
        (state = blocks[a + 1],
         prefix = vcat(node.prefix, collect(outcome_tuple(a))),
         depth = node.depth + NA,
         weight = w)
        for a in branch_outcomes(node.depth, b, use_symmetry)
    ]
end

"""
    f(node, p, cutoff, nr, b) -> (error sum, pruned mass, pruned count)

Task of the distributed driver: continue the DFS below `node` and multiply the result
by the node weight.
"""
function f(
    node::NamedTuple,
    p::Float64,
    cutoff::Float64,
    nr::Int,
    b::Symbol
)::Tuple{Float64, Float64, Int}
    prefix = zeros(Int, NA * (nr - 1))
    prefix[1:node.depth] .= node.prefix

    err, ps, cnt = dfs_error_sum!(
        node.state,  # current conditional state
        prefix,  # current outcome
        node.depth,  # next recursion depth
        p,
        nr,
        b;
        cutoff = cutoff
    )
    return (node.weight * err, node.weight * ps, node.weight * cnt)
end
