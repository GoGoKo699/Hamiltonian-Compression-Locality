# The compressed field interface

## Codeword manifold and independently tunable fields

Let $`C`$ be a binary linear code with length $`n`$, dimension $`k\ge 1`$, and minimum Hamming distance $`d\ge 1`$. Write a parity-check matrix as $`H\in\mathbb F_2^{r\times n}`$, with rows $`h_a`$. Redundant checks are allowed. For a binary vector $`h`$, put $`Z^h=\prod_{i=1}^n Z_i^{h_i}`$ (the notation means a tensor product with a factor $`Z`$ exactly at the indicated positions). Define

```math
C=\{x\in\mathbb F_2^n:Hx=0\},\qquad
\mathcal H_C=\mathrm{span}\{|x\rangle:x\in C\},\qquad
H_0=-J\sum_{a=1}^r Z^{h_a},\quad J>0.
```

Every check has eigenvalue +1 on every codeword and at least one check has eigenvalue −1 on a non-codeword. Thus the ground space of $`H_0`$ is exactly $`\mathcal H_C`$, with dimension $`2^k`$. When a non-codeword exists, the gap above this space is at least $`2J`$. The field family is

```math
H(\lambda)=H_0+\sum_{i=1}^n\lambda_i Z_i,
\qquad \lambda\in\mathbb R^n.
```

The fields commute with the checks and therefore preserve the entire codeword manifold. If $`\sum_i|\lambda_i|\lt J`$, the energies of all codewords remain below those of all non-codewords, so the manifold is also an isolated low-energy band. Individual field pulses preserve it exactly, with no need to invoke an energy-gap approximation.

A low-density parity-check (LDPC) family has parity checks of bounded weight and, in the usual bounded-degree definition, each variable belongs to a bounded number of checks. Thus the penalty Hamiltonian is a sum of bounded-body terms. The lower bounds below use only the dimension and Hamming distance; sparse checks supply bounded-body examples (not necessarily geometrically local on a fixed-dimensional lattice). A good code family has $`k/n`$ and $`d/n`$ bounded below by positive constants as length increases. Such classical LDPC families exist, beginning with [Gallager’s construction](https://doi.org/10.1109/TIT.1962.1057683) and including [Sipser–Spielman expander codes](https://cs-www.cs.yale.edu/homes/spielman/PAPERS/expandersIT.pdf).

## Maximal exact compression

Fix once and for all an arbitrary isometry

```math
V:(\mathbb C^2)^{\otimes k}\longrightarrow\mathcal H_C.
```

Because the dimensions are equal, the range is all of $`\mathcal H_C`$. No requirement is placed on the map beyond isometry and this range: it need not be linear over the binary field, Clifford, computational-basis preserving, or efficiently implementable. The compressed fields and their target rotations are

```math
O_i=V^\dagger Z_iV,
\qquad U_i(\theta)=e^{-i\theta O_i}
                 =\cos\theta\,I-i\sin\theta\,O_i.
```

Each $`O_i`$ is a Hermitian unitary (an involution), and the $`O_i`$ commute. This follows from invariance of the codeword manifold under every original $`Z_i`$. In the orthonormal compressed basis $`|\psi_x\rangle=V^\dagger|x\rangle`$ they satisfy

```math
O_i|\psi_x\rangle=(-1)^{x_i}|\psi_x\rangle.
```

The same tensor-product structure and the same $`V`$ must serve **all** independently addressable fields. A different change of basis for each field, if not charged as part of its implementation, does not meet this interface.

The original field rotation $`e^{-i\theta Z_i}`$ uses just one one-qubit gate. The objective is to implement each corresponding $`U_i(\theta)`$ on the compressed register, which represents every superposition of permitted codewords. This is stronger than preserving the minimizing configurations of one known diagonal objective. The lower bounds do not restrict algorithms that solve only a single classical instance, choose a representation conditional on the particular field, or exploit joint compilation of a fixed weighted sum.

## Normalized Hilbert–Schmidt error and Pauli influence

For operators on $`k`$ qubits use

```math
\tau(A)=2^{-k}\mathrm{Tr}(A),\quad
\langle A,B\rangle_2=\tau(A^\dagger B),\quad
\|A\|_2=\sqrt{\tau(A^\dagger A)}.
```

The norm $`\|A\|_2`$ uses the normalized Hilbert–Schmidt convention throughout, with the register size indicated by context. All Pauli strings in $`\mathcal P_k=\{I,X,Y,Z\}^{\otimes k}`$ form an orthonormal basis. For any operator $`A`$, write

```math
A=\sum_{P\in\mathcal P_k} a_P P,
\qquad a_P=\tau(P^\dagger A),\qquad
\|A\|_2^2=\sum_P|a_P|^2.
```

The Pauli weight $`|P|\in\{0,\ldots,k\}`$ counts nonidentity factors. Define the total Pauli influence and the Pauli degree by

```math
\mathcal I(A)=\sum_P |P|\,|a_P|^2,
\qquad
\deg(A)=\max\{|P|:a_P\ne 0\}.
```

A degree bound $`w`$ means that an operator is a sum of Pauli strings, each touching at most $`w`$ qubits. It need not be supported on one set of at most $`w`$ qubits. An operator with a single support of size $`w`$ has degree at most $`w`$, but the converse fails. Distinguish these notions when interpreting [the spare-width bound](width.md).

For a unitary $`A`$, the squared Pauli coefficients sum to one, so $`\mathcal I(A)\le k`$. It is a weighted spectral quantity, not itself a gate-count metric: e.g. a tensor product of one-qubit Paulis has large influence and requires no two-qubit gates. The [gate-count](gates.md) and [depth](depth.md) arguments use special additional information about the target rotation.

## Native circuit model

For the maximal-compression gate and depth theorems, each implementation consists of arbitrary one-qubit gates and arbitrary two-qubit gates on data and optionally ancillary qubits. The connectivity may be all-to-all. Count every two-qubit gate, including those involving only ancillas. Two-qubit depth is the number of layers of disjoint two-qubit gates; arbitrary one-qubit gates may be interspersed and are not counted in this depth.

We allow clean ancillary qubits initialized in a product state and returned exactly to it. We also allow dirty ancillas under the requirement that the claimed data unitary be implemented for every input state of those ancillas with exact restoration, including restoration of correlations with a reference. Hence, for a lower bound, it is legitimate to choose a product state for all dirty ancillas. There is no pre-shared entanglement supplied as a free resource, measurement or classical feedforward, postselection, or uncharged quantum communication.

Let the induced data unitary of the circuit for field $`i`$ be $`W_i`$. The approximation condition is

```math
\|W_i-U_i(\theta)\|_2\le\delta.
```

An operator-norm guarantee at the same tolerance is stronger and implies this condition. The unitary error may be defined after choosing an overall phase, since such a phase can be included without changing influence or the absolute normalized trace. This model does not include general noisy channels, approximate ancillary return, or a mixed-state calculation that measures only some output statistics.

The [spare-width circuit theorem](spare_circuits.md#register-and-accuracy) lets the same code occupy a subspace of a larger persistent register. It measures joint vector error including the returned transient qubits on that subspace only. This extension also covers minimum width with approximate joint return.

Continue to [the encoding-independent influence theorem](influence.md).
