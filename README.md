# Hamiltonian Compression Locality

**Can a quantum register that exactly compresses a constrained Hamiltonian preserve inexpensive local field control?**

For an entire binary-code manifold, maximal compression can impose a fundamental cost even when the logical basis is completely unrestricted. This project proves a distance–influence inequality and turns it into native two-qubit gate-count and depth lower bounds for independently requested field rotations. The orders are attained by parity-tree circuits.

## Model

Let a binary linear code have length $`n`$, dimension $`k`$, and minimum Hamming distance $`d`$. Its codeword span is the ground manifold of a commuting parity-check Hamiltonian. A single arbitrary exact isometry $`V`$ maps the $`k`$-qubit register onto this entire manifold. Every original one-qubit field $`Z_i`$ becomes $`O_i=V^\dagger Z_iV`$. The same encoding must implement every independently tunable field, preserving arbitrary quantum superpositions.

## Results

The encoding-independent theorem is

```math
\boxed{\sum_{i=1}^n\mathcal I(O_i)\ge kd,}
\qquad
\mathcal I(A)=\sum_P |P|\,|2^{-k}\mathrm{Tr}(P^\dagger A)|^2.
```

Here $`|P|`$ is the number of nonidentity factors in the Pauli string. In particular the mean influence is at least $`kd/n`$, regardless of whether the compression is Clifford, nonlinear, or an arbitrary change of basis. The same theorem gives a stable lower bound on the Pauli degree of approximating field operators.

For a good classical LDPC family, both $`k`$ and $`d`$ grow linearly with $`n`$. Fix a rotation angle $`0\lt\theta\lt\pi/2`$ and a sufficiently small constant normalized Hilbert–Schmidt error. The table gives the optimal orders over all common encodings. Each mean is taken uniformly over the original fields.

| Independent field control | Original register | Best at minimum width |
|---|---:|---:|
| Mean native two-qubit gate count | 0 | $`\Theta(n)`$ |
| Mean native two-qubit depth | 0 | $`\Theta(\log n)`$ |

Every common encoding obeys the [gate-count](science/gates.md) and [depth](science/depth.md) lower bounds. A constant fraction of the fields require logarithmic depth. An affine generator encoding attains both orders exactly with balanced CNOT parity trees, no extra workspace and unrestricted connectivity. The angle restriction matters. At $`\theta=\pi/2`$, a parity rotation is a product of single-qubit Paulis up to phase.

The circuit model allows arbitrary one- and two-qubit gates and all-to-all connectivity, with exact ancillary return. These bounds concern a reusable quantum interface. They do not establish costs for optimizing one fixed classical instance or jointly compiling a known weighted sum.

### A finite example

For the binary Hamming code with parameters $`[7,4,3]`$, a particular generator encoding gives the seven Pauli weights 1, 1, 2, 1, 2, 2, 3. Their sum is 12, exactly saturating the distance–influence bound. For the angles above, the parity trees use ten CNOTs across seven separate rotations. In every logical basis, exact implementation requires at least five two-qubit gates in total.

## Reading routes

- [Scientific account](science/README.md): full definitions and proof progression, from distance to influence, native gate count, depth, and a separate spare-width result.
- [Learning route](learning/README.md): Montanaro–Osborne anchor, source-to-project bridge, and [30 milestones](learning/MILESTONES.md).
- [Reproducible finite checks](verification/README.md): exact codeword enumeration, explicit parity circuits, and matrix checks of the proof identities and bounds.
- [Related work and bibliography](references/RELATED_WORK.md): the precise relationship to constrained Hamiltonians, classical coding, quantum Boolean functions, and circuit synthesis.

To reproduce the finite checks from the repository root:

```bash
python -m pip install -r verification/requirements.txt
python verification/verify.py
```

## Open question

What is the sharp tradeoff between extra persistent encoded width and the cost of independently tunable field rotations, with arbitrary encodings? At minimum width, the lower bounds and parity trees determine the asymptotic orders. The separate erasure result constrains exact single-support field observables at larger widths, but does not yet settle the native-circuit tradeoff there.

## Purpose and contact

This repository serves as a record of the work and a guide for the author’s self-directed learning. For discussion or potential collaboration, please contact Ruge Lin at [gogoko699@gmail.com](mailto:gogoko699@gmail.com).
