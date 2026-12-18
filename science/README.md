# Scientific account

The project asks what remains of native local control when a constrained Hamiltonian manifold is compressed to the minimum number of qubits capable of representing all of its quantum states.

## Reading route

1. [Model and resource definitions](model.md): classical parity constraints, the codeword manifold, a common arbitrary exact compression, independent field rotations, and charged circuit resources.
2. [Encoding-independent influence theorem](influence.md): a Hamming-distance bound on Pauli influence, valid in every logical basis, with a stable approximate-degree consequence.
3. [Native two-qubit gate cost](gates.md): average and per-field lower bounds for exact and approximate requested rotations, with a matching affine parity implementation in asymptotic order.
4. [Entangling depth](depth.md): a Choi-state light-cone argument, giving logarithmic depth for a constant fraction of fields.
5. [Spare encoded width](width.md): an erasure argument relating persistent width to the single-support sizes of exact deterministic field observables.

## Main result

For a binary linear code of length $`n`$, dimension $`k`$ and minimum Hamming distance $`d`$, local fields on the original constraints are $`Z_i`$. A common isometry onto the entire codeword manifold maps them to $`O_i=V^\dagger Z_iV`$. Their total normalized Pauli influence is bounded below by

```math
\sum_{i=1}^n\mathcal I(O_i)\ge kd.
```

For good LDPC code families this forces linear approximate Pauli degree somewhere in the field family. For a fixed angle $`0\lt\theta\lt\pi/2`$ and sufficiently small fixed normalized Hilbert–Schmidt error, every encoding requires at least linear mean two-qubit gate count and at least logarithmic depth for a constant fraction of the separately requested field rotations. A binary affine encoding with balanced CNOT parity trees attains the gate-count and depth orders.

The claims do not assert that a jointly compiled evolution of a known Hamiltonian sum obeys an additive field-by-field lower bound. They also do not rule out solving a fixed classical optimization problem with a narrower representation of its solution. Their scope is the reusable quantum interface preserving all codeword superpositions and independently tunable original fields.

## What is open

The optimal constants in the approximate gate and depth bounds, sharper tradeoffs at intermediate persistent encoded width, and analogous limits under measurement/feedforward or approximate ancillary return are not established here.
