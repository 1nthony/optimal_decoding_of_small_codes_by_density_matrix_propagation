using SparseArrays

######### Code parameters of T2 = [9,2,5] #########
const D = 5  # code distance
const ND = 9  # number of data qubits
const NA = 7  # number of ancillary qubits
const N = ND + NA  # number of physical qubits

######### Initial data state |0…0⟩⟨0…0| #########
const initial = sparse([1], [1], [1], 2^ND, 2^ND)
