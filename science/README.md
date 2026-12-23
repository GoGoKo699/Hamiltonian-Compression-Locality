# Scientific account

The project asks what remains of native local control when a constrained Hamiltonian manifold is compressed to minimum width or slightly above it.

## Reading route

1. [Model and resource definitions](model.md) introduces classical parity constraints, the codeword manifold, a common arbitrary exact compression, independent field rotations, and charged circuit resources.
2. [Encoding-independent influence theorem](influence.md) gives a Hamming-distance bound on Pauli influence, valid in every logical basis, with a stable approximate-degree consequence.
3. [Native two-qubit gate cost](gates.md) gives average and per-field lower bounds for exact and approximate requested rotations, with a matching affine parity implementation in asymptotic order.
4. [Entangling depth](depth.md) uses a Choi-state light-cone argument, giving logarithmic depth for a constant fraction of fields.
5. [Spare encoded width](width.md) uses an erasure argument relating persistent width to the single-support sizes of exact deterministic field observables.
6. [Native circuits with spare qubits](spare_circuits.md) compares rotations within a low-cost subset and uses erasure, state discrimination and a candidate list to bound the two-qubit costs.

## Main result

For a binary linear code of length $`n`$, dimension $`k`$ and minimum Hamming distance $`d`$, local fields on the original constraints are $`Z_i`$. A common isometry onto the entire codeword manifold maps them to $`O_i=V^\dagger Z_iV`$. Their total normalized Pauli influence is bounded below by

```math
\sum_{i=1}^n\mathcal I(O_i)\ge kd.
```

For good LDPC code families this forces linear approximate Pauli degree somewhere in the field family. At minimum width, for a fixed angle $`0\lt\theta\lt\pi/2`$ and sufficiently small fixed normalized Hilbert–Schmidt error, every encoding requires at least linear mean two-qubit gate count and at least logarithmic depth for a constant fraction of the separately requested field rotations. A binary affine encoding with balanced CNOT parity trees attains the gate-count and depth orders.

[Theorem 4](spare_circuits.md#theorem-4) extends both mean orders to any fixed number of spare encoded qubits. The comparison uses a joint error test on the code and its returned workspace, allowing arbitrary extensions outside that subspace. With $`s`$ spare qubits, the lower bound for one plus the mean count scales at least as $`n/(4^s(s+1))`$. For fixed $`0\lt\eta\lt 1/2`$ the optimal mean depth stays logarithmic up through $`s\le(1/2-\eta)\log_2 n`$.

The claims do not assert that a jointly compiled evolution of a known Hamiltonian sum obeys an additive field-by-field lower bound. They also do not rule out solving a fixed classical optimization problem with a narrower representation of its solution. Their scope is the reusable quantum interface preserving all codeword superpositions and independently tunable original fields.

## What is open

The optimal constants, the sharp tradeoffs at growing persistent width, and the corresponding limits with adaptive measurements or discarded workspace remain open.
