using SparseArrays

######### Code parameters of the rotated surface code [[9,1,3]] #########
const D = 3  # code distance
const ND = 9  # number of data qubits
const NA = 8  # number of measure (ancillary) qubits
const N = ND + NA  # number of physical qubits
const NCHECKS = 4  # checks reconstructed by the final data readout
