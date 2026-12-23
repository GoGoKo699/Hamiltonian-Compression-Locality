# Hamiltonian Compression Locality

**Can a quantum register that exactly compresses a constrained Hamiltonian preserve inexpensive local field control?**

**A fixed number of spare qubits cannot restore cheap control.** Fix a rotation angle strictly between zero and $`\pi/2`$ and allow sufficiently small constant error. For a good binary linear code family, storing the entire codeword manifold in $`k+O(1)`$ qubits forces linear mean two-qubit gate count and logarithmic mean depth for independently requested field rotations. This holds for every common encoding, even when the circuit is tested only on the encoded states. Balanced parity trees attain both orders.

## Model

Let a binary linear code have length $`n`$, dimension $`k`$, and minimum Hamming distance $`d`$. Its codeword span is the ground manifold of a commuting parity-check Hamiltonian. At minimum width a single arbitrary exact isometry $`V`$ maps the $`k`$-qubit register onto this entire manifold. Every original one-qubit field $`Z_i`$ becomes $`O_i=V^\dagger Z_iV`$. With $`s`$ spare qubits the codewords can instead occupy any orthonormal set on $`k+s`$ qubits. The target rotation gives each encoded word $`x`$ the phase $`e^{-i\theta(-1)^{x_i}}`$. The same encoding must serve every independently tunable field on arbitrary superpositions.

## Results

At minimum width the distance–influence theorem gives

```math
\boxed{\sum_{i=1}^n\mathcal I(O_i)\ge kd.}
```

The total Pauli influence is

```math
\mathcal I(A)=\sum_P |P|\,|2^{-k}\mathrm{Tr}(P^\dagger A)|^2.
```

Here $`|P|`$ is the number of nonidentity factors in the Pauli string. In particular the mean influence is at least $`kd/n`$, regardless of whether the compression is Clifford, nonlinear, or an arbitrary change of basis. The same theorem gives a stable lower bound on the Pauli degree of approximating field operators.

For a good classical LDPC family, both $`k`$ and $`d`$ grow linearly with $`n`$. Fix a rotation angle $`0\lt\theta\lt\pi/2`$ and a sufficiently small constant root-mean-square vector error on the encoded basis, including the returned workspace. The table gives the optimal orders over all common encodings. Each mean is taken uniformly over the original fields.

| Independent field control | Original register | Best at any fixed spare width |
|---|---:|---:|
| Mean native two-qubit gate count | 0 | $`\Theta(n)`$ |
| Mean native two-qubit depth | 0 | $`\Theta(\log n)`$ |

The [minimum-width count](science/gates.md) and [depth](science/depth.md) proofs use the trace of each rotation. With one spare qubit that trace can vanish despite perfect action on the code. The [spare-width circuit theorem](science/spare_circuits.md) compares pairs of rotations and asks how many relative code bits remain readable after erasing some wires. It proves the table for every fixed number of spare qubits. A constant fraction of fields incur each lower bound.

For $`s`$ spare qubits, the mean two-qubit gate count $`\bar g`$ obeys

```math
1+\bar g=\Omega\!\left(\frac{n}{4^s(s+1)}\right).
```

Mean depth remains logarithmic in optimal order even for $`s\le(1/2-\eta)\log_2 n`$ with fixed $`0\lt\eta\lt 1/2`$. The upper bounds use an affine generator encoding and balanced CNOT trees with unrestricted connectivity and no workspace. At $`\theta=\pi/2`$ a parity rotation reduces to a product of one-qubit Paulis up to phase.

The circuit model allows arbitrary one- and two-qubit unitaries. The spare-width theorem permits approximate joint return on the code and puts no condition on unused states. A single optimization instance, a jointly compiled weighted sum and discarded workspace lie outside this guarantee.

### A finite example

For the binary Hamming code with parameters $`[7,4,3]`$, a particular generator encoding gives the seven Pauli weights 1, 1, 2, 1, 2, 2, 3. Their sum is 12, exactly saturating the distance–influence bound. For the angles above, the parity trees use ten CNOTs across seven separate rotations. At minimum width in every logical basis, exact implementation requires at least five two-qubit gates in total.

## Reading routes

- [Scientific account](science/README.md) gives the model and full proof sequence.
- [Learning route](learning/README.md) connects the Montanaro–Osborne paper to [30 milestones](learning/MILESTONES.md).
- [Reproducible finite checks](verification/README.md) include parity circuits, ancillary leakage and decoding after erasure.
- [Related work](references/RELATED_WORK.md) compares constrained Hamiltonians, classical coding, influence and state discrimination.

Run the finite checks from the repository root.

```bash
python -m pip install -r verification/requirements.txt
python verification/verify.py
```

## Open question

How many spare qubits first allow constant mean two-qubit depth? For good codes at the stated angle and accuracy, bounded mean depth requires $`s\ge\tfrac12\log_2 n-O(\log\log n)`$. Keeping all $`n`$ physical wires suffices. The sharp depth and count tradeoffs between those regimes remain open.

## Purpose and contact

This repository serves as a record of the work and a guide for the author’s self-directed learning. For discussion or potential collaboration, please contact Ruge Lin at [gogoko699@gmail.com](mailto:gogoko699@gmail.com).
