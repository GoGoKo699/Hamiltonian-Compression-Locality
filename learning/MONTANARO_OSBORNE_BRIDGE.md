# From quantum Boolean influence to Hamiltonian compression

## Educational anchor and reading plan

Ashley Montanaro and Tobias J. Osborne, [*Quantum boolean functions*, arXiv:0810.2435v5](https://arxiv.org/abs/0810.2435v5), revised 24 August 2010; published in the *Chicago Journal of Theoretical Computer Science*, 2010(1). Use the [versioned full text](https://arxiv.org/html/0810.2435v5). The following sections are the entry route, not an instruction to read the whole paper.

| Anchor location | Foundation supplied | Project step |
|---|---|---|
| §2 and §3, Definition 1 | Normalized operator norms; a Hermitian unitary squaring to identity as a quantum Boolean function; sign-valued phase oracles. | Interpret the compressed field as an involution, even in an arbitrary logical basis. |
| §5, Fourier analysis, beginning at Eq. (19) | Expansion in tensor products of Pauli matrices, with normalized operator inner product and coefficient orthogonality. | Define Pauli weight, degree and squared coefficient mass on the logical tensor product. |
| §10, Definition 66 and Proposition 67 | Influence of one qubit and total influence, expressed as weighted squared Fourier coefficients. | Identify the statistic whose family-wide sum the code distance constrains. |
| §10, Lemma 68 | Local derivative and a commutator representation of influence. | Recover a discrete three-Pauli commutator formula, then express its terms in the joint codeword eigenbasis. |
| §§6.1–6.2 and §7.1 | Operator-state correspondence using maximally entangled pairs and Pauli-labeled measurements. | Interpret unitary influence as a count of nonidentity Bell outcomes before analyzing circuit light cones. |

The anchor treats quantum Boolean functions and their Fourier analysis. It is not the source of the project's joint code-distance inequality or the independently addressable gate/depth/width bounds. Those arguments are developed in the linked science pages.

## Connecting the notation

In the anchor, an operator on a tensor product of qubits is denoted by a quantum Boolean function, and each Pauli character is indexed by a word over four symbols. The physical code has length n. The anchor's qubit count becomes k for the minimum-width proof, and m = k + s when analyzing a comparison on a register with s spare qubits.

| Project object | Meaning |
|---|---|
| n, k, d | Code length, logarithm of code cardinality, and minimum Hamming distance. |
| C | Set of binary codewords; its span means the span of the corresponding computational basis states. |
| V | Isometry from the k-qubit logical space onto that physical codeword span. |
| `O_i` | The compression of physical Z on site i, a logical Hermitian involution. |
| P | A logical Pauli string, the analogue of a character in the anchor's §5. |
| `a_P` | Normalized Fourier coefficient of the operator at P. |
| `I(A)` in the anchor; `𝓘(A)` here | Total Pauli influence; the project extends the weighted coefficient formula to general logical operators A, not just Hermitian involutions. |
| `U_i`, `W_i` | The requested field rotation and a possible circuit realization or approximation on the logical data. |

For a logical operator A, use normalized trace with

```math
\tau(A)=2^{-k}\mathrm{Tr}(A),\qquad
\|A\|_2^2=\tau(A^\dagger A).
```

The Pauli coefficients and influence are

```math
a_P=\tau(P^\dagger A),\qquad
\mathcal I(A)=\sum_P |P|\,|a_P|^2.
```

Here the weight notation |P| means the number of nonidentity factors of P. For a unitary, the squared coefficient magnitudes sum to one. Thus influence is the average number of nonidentity Pauli factors, not the largest Pauli weight in its expansion. For a Hermitian involution this is the same influence formula as in the anchor's Proposition 67. The normalized Hilbert–Schmidt norm here is not the unnormalized matrix norm.

## A worked example with the binary Hamming code

Start with three local parity constraints on seven bits, represented by the parity-check matrix H over the binary field:

```math
H=
\begin{pmatrix}
1&0&1&0&1&0&1\\
0&1&1&0&0&1&1\\
0&0&0&1&1&1&1
\end{pmatrix}.
```

In the Hamiltonian model a violation raises the energy by twice the positive coupling J; adding the constant 3J would turn the penalty into a sum of nonnegative terms. It has rank three, so the space of words satisfying all parity checks has sixteen elements. Every column of H is nonzero and distinct, so no codeword can have Hamming weight one or two. The word 0010110 is a codeword of weight three. The parameters are n=7, k=4 and d=3.

An explicit full-rank generator matrix with rows indexed by the four logical bits is

```math
G=
\begin{pmatrix}
0&0&1&0&1&1&0\\
0&0&1&1&0&0&1\\
0&1&0&0&1&0&1\\
1&0&0&0&0&1&1
\end{pmatrix}.
```

It satisfies the parity constraints, and a logical binary row u maps to the physical codeword uG, with arithmetic modulo two. The corresponding isometry is the map on computational-basis states

```math
V|u\rangle=|uG\rangle.
```

For physical site i, let g_i be column i of G. Its compressed operator is the sign of the binary inner product of u and g_i:

```math
O_i|u\rangle=(-1)^{u\cdot g_i}|u\rangle.
```

Hence O_i is a Pauli Z string on the positions in which that column is one. Writing Z_j for logical site j, the seven operators are

| Physical site | Logical Pauli string | Influence |
|---|---|---:|
| 1 | Z4 | 1 |
| 2 | Z3 | 1 |
| 3 | Z1 Z2 | 2 |
| 4 | Z2 | 1 |
| 5 | Z1 Z3 | 2 |
| 6 | Z1 Z4 | 2 |
| 7 | Z2 Z3 Z4 | 3 |

The total influence is twelve, exactly kd. This is one example of a good coordinate basis saturating the finite lower bound, not a proof that every code or basis is optimal.

Take field 7 as a circuit example. To apply the rotation by angle theta, first compute the parity of logical bits 2, 3 and 4 into bit 4 with CNOTs from 2 to 4 and 3 to 4. Apply the one-qubit rotation

```math
\exp(-i\theta Z_4)
```

and reverse both CNOTs. The four two-qubit gates and the one-qubit rotation implement

```math
\exp(-i\theta Z_2Z_3Z_4)
```

on arbitrary superpositions, with no ancillary register or measurement. For larger support, a balanced parity tree computes and reverses the parity in logarithmic two-qubit depth. Before compression the corresponding physical rotation acts on only site 7. The example shows why preserving the full feasible subspace and shrinking its dimension are different from preserving locality for its controls.

## The new steps beyond the anchor

**From a single operator to an entire jointly commuting family.** The project starts with the same Pauli influence but uses a shared eigenbasis labeled by physical codewords. For a logical site, summing squared commutators against its three nonidentity Paulis produces eight times the influence contributed by that site:

```math
\sum_{\alpha\in\{X,Y,Z\}}
\|[A,\sigma_j^\alpha]\|_2^2=8 I_j(A).
```

Here I_j(A) denotes the local influence from the anchor, the sum of squared coefficients of strings nonidentity at position j. To see the factor eight, a Pauli string with a nonidentity factor at site j anticommutes with two of those three probes. Each nonzero commutator contributes four times its squared coefficient, and different strings are orthogonal in the normalized operator inner product.

Now conjugate a logical probe through V and express it between physical codewords. A matrix element between distinct codewords c and c' contributes to every physical field on which their bits disagree. Summing over fields yields a factor of four times their Hamming distance. The sum is therefore at least four times d multiplied by the off-diagonal squared mass of that probe. For one logical site, the sum of the three squared diagonal expectation values in any codeword state is bounded by one, by positivity of its one-qubit reduced density matrix. The three probes have total squared mass three, so at least two units of mass are off-diagonal. Combining these facts and summing over all logical sites gives

```math
\sum_{i=1}^n\mathcal I(O_i)\geq kd.
```

The detailed argument is [the influence theorem](../science/influence.md); neither linearity of C nor any assumption that V is a classical map or Clifford circuit enters it. Affine coordinates provided the worked example only.

**From influence to the requested unitary's circuit.** Because each compressed field squares to identity, its phase rotation has the expansion

```math
U_i=\cos\theta\,I-i\sin\theta\,O_i.
```

All nonidentity Pauli coefficients are therefore the corresponding coefficients of O_i multiplied by a scalar of magnitude sin(theta). The normalized trace of U_i has magnitude at least cos(theta) for angles strictly between zero and pi/2, even when the field has nonzero trace. The gate theorem uses both this trace constraint and the influence statistic. For exact rotations at angles strictly between zero and pi/2, circuit component factorization and the two-point spectrum give a particularly strong argument; the approximate theorem instead uses norm continuity and tensor-product trace bounds. Both are developed in [the gate account](../science/gates.md).

**Why depth needs a different argument.** Applying a unitary to the data halves of independent EPR pairs creates a state whose measurement in the product Bell basis has probabilities given by the squared normalized Pauli coefficients. Its expected number of nonidentity Bell labels is influence, and its all-identity probability is the squared normalized trace. A shallow circuit's backward cones contain only limited sets of independent input cells. Coloring overlapping cones creates classes with mutually independent Bell events. The resulting influence bound, together with the code distance and approximation thresholds, establishes the depth theorem. This is the role of the operator-state correspondence in the project; the [depth proof](../science/depth.md) supplies the new light-cone and coloring steps.

## A spare qubit and a vanishing trace

Encode the four even-parity words in three qubits. The operator $`Z_1Z_2Z_3`$ equals the identity on this code. Multiply each physical rotation by that operator to get $`W_i=Z_1Z_2Z_3 e^{-i\theta Z_i}`$. Expanding the exponential shows that the two resulting strings have weights two and three. The identity coefficient vanishes despite exact action on the four encoded states.

Now compare two different rotations. The extra parity factors cancel and the product has normalized trace

```math
\tau_3(W_1^\dagger W_2)=\cos^2\theta .
```

Its Hermitian part is $`\cos^2\theta\,I+\sin^2\theta\,Z_1Z_2`$. Measuring it reveals whether the first two bits agree. At $`\theta=\pi/4`$ the two possible values are one and zero. Losing the first qubit removes the parity term from this particular observable. This illustrates how the Pauli weight controls vulnerability to erasing a random set of wires.

The [general argument](../science/spare_circuits.md) chooses comparison partners by overlap with the code. It uses the anchor's Bell-basis calculation on the entire register, including inputs outside the code. With transient qubits present, summing over their final states retains at least the probability contributed by exact return. This allows the trace and influence estimates to survive arbitrary circuit behavior off the code.

### From relative bits to a list of words

A good test for one bit may disturb a test for another. Instead take the [pretty-good measurement](../science/spare_circuits.md#obtain-one-guess-for-every-relative-bit) for the ensemble of surviving words. Grouping its answers by one relative bit gives the corresponding binary measurement. It costs at most twice the best binary error for each grouping.

To see why a list is needed, take $`(a,a,b,b)`$ with the first bit as reference. Knowing every relative bit reveals $`a\oplus b`$. For parity zero the possible words are 0000 and 1111. For parity one they are 0011 and 1100. One unknown reference bit doubles the list. With many references, distance controls the list even when some relative bits are wrong. The dimension left after erasure cannot support short lists with high success, so some comparisons must have high influence.

The [30 milestones](MILESTONES.md) give the integrated learning order. The [scientific account](../science/README.md) separates the support, influence, count and depth results and specifies the error model of each.
