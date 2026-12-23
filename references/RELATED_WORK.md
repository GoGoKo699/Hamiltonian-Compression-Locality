# Related work and scope of the comparison

The question here is the cost of an **exact reusable compression of a family of
independently controllable diagonal fields**. Let a binary code have length
$`n`$, size $`2^k`$, and minimum Hamming distance $`d`$. An arbitrary isometry
from $`k`$ qubits onto its codeword span carries the physical fields $`Z_i`$
to logical involutions $`O_i`$. The argument bounds the sum of their
Pauli-weight expectations from below by $`kd`$ and then bounds individually requested
field-rotation circuits. The representation is fixed across the family,
and the quantum state throughout the feasible manifold must be preserved.
These requirements are stronger than preserving an optimum of a fixed
classical objective.

This is a targeted comparison of the central result with closely related
methods, not an exhaustive review or a priority certificate.
Bibliographic metadata is collected in [bibliography.bib](bibliography.bib).

## 1. Ising instance reduction

**Thai et al. (2022), FastHare; Mao et al. (2026), GeneralHare.**
[FastHare](https://arxiv.org/abs/2205.05004) reduces a quadratic Ising
optimization instance by identifying groups of spins with constrained
relative values in optimal solutions. GeneralHare extends this idea to
[general-order Ising-like objectives](https://arxiv.org/abs/2607.19871).
In particular, the GeneralHare preprint, [Sections 4.1.3 and 4.2](https://arxiv.org/pdf/2607.19871),
defines a generalized group by a fixed relative sign pattern: the group
appears in that pattern or its overall sign reversal in every ground
state. A group contraction consequently retains one binary variable;
after a sign convention has been fixed, each objective term keeps or
loses that variable according to the parity of its intersection with the
contracted group. The paper develops efficient sufficient tests and
benchmarks reductions in the size of the optimization instance.

This is a classical restriction of the input instance's objective
function. A strict group certificate can validly represent all ground
states of that instance, but it does not assert a lower bound for
coherent operations on an entire parameter-independent feasible
manifold. Nor is a general linear parity constraint equivalent to a
single relative-sign group. For example, a relation among three or more
bits can force a coordinate to be the parity of free coordinates,
rather than equal or opposite to one free coordinate. The present
model allows those more general constraints and any quantum change of
logical basis. It asks what must be paid for the family of logical
field rotations, even when the feasible-subspace reduction is already
given exactly. No efficiency claim is made about finding the optimum of
an arbitrary Ising instance.

## 2. Qubit encodings and symmetry tapering

**Bravyi, Gambetta, Mezzacapo, and Temme (2017).**
[Tapering off qubits to simulate fermionic Hamiltonians](https://arxiv.org/abs/1701.08213)
is a particularly important precedent for using classical code
structure and symmetries in quantum compression. In Sections IV–VI,
an efficiently decodable classical LDPC parity-check matrix encodes
fixed-particle-number occupation strings as syndromes; the code's
distance helps ensure injectivity on those strings. The paper derives
resource and sparsity guarantees for the resulting simulator
Hamiltonians. Section VII also describes eliminating qubits associated
with discrete Pauli symmetries through a Clifford change of basis and
restriction to a chosen sector.

The roles of the classical code and the resource are different here.
The *codewords themselves*, not the collection of fixed-weight strings
mapped to syndromes, label the feasible manifold. Its dimension is
exactly $`2^k`$. The present question is not to construct a sparse
encoding of a particular fermionic Hamiltonian, but to prove a lower
bound valid for every logical basis representing all coordinate fields.
A simulator that is sparse in a chosen representation, or a Clifford
tapering scheme that succeeds for a useful set of observables, is not
in conflict with this theorem. Conversely, the theorem is not a
general obstruction to fermionic symmetry tapering.

**Sawaya et al. (2020).**
[Resource-efficient digital quantum simulation of d-level systems for
photonic, vibrational, and spin-s Hamiltonians](https://doi.org/10.1038/s41534-020-0278-0)
compares encodings such as binary and Gray-code representations of
multilevel systems. It quantifies how the Hamming distances between
bitstrings encoding connected levels, operator sparsity, and encoding
conversions affect Trotterized circuit resource requirements. Those are
constructive comparisons of selected level encodings for specified
operators. Here distance is measured *between physical feasible
codewords*, while the conclusion must hold even for a logical basis
whose vectors are arbitrary complex superpositions of those codewords.
The jointly tunable commuting coordinate operators and the
arbitrary-isometry quantifier are essential differences.

**Jiang et al. (2020).**
[Optimal fermion-to-qubit mapping via ternary trees with applications to
reduced quantum states learning](https://doi.org/10.22331/q-2020-06-04-276)
establishes an average Pauli-weight lower bound for mutually
anticommuting Majorana operators represented by Pauli strings
(Theorem 1) and a corresponding ternary-tree construction. This is
a precise prior example of deriving an unavoidable encoding cost,
rather than comparing a few encoding choices. Its obstruction uses the
Majorana anticommutation relations. The present operators commute and
need not individually be Pauli strings: the lower bound concerns their
full Pauli expansions, with the distance of their common eigenvalue
labels controlling the sum of influences.

## 3. Parity representations and redundant qubit architectures

**Lechner, Hauke, and Zoller (2015); Pastawski and Preskill (2016).**
The [LHZ architecture](https://doi.org/10.1126/sciadv.1500838) represents
pair interactions using local fields on additional physical variables
while enforcing consistency with local interactions. [Pastawski and
Preskill](https://doi.org/10.1103/PhysRevA.93.052325) describe the
redundancy in classical error-correcting-code terms and study decoding
against bit-flip noise. Their direction of the trade-off is complementary
to exact compression: redundant coordinates preserve local tunability
and permit decoding. Here retaining the original $`n`$ coordinates likewise
allows every coordinate field rotation to act on only one physical qubit,
whereas reducing the width all the way to $`k`$ may force many-qubit
logical gates. The present theorem does not evaluate error-correction
performance under an annealer's noise.

**Ender et al. (2022); Drieb-Schön et al. (2023).**
[Modular Parity Quantum Approximate
Optimization](https://doi.org/10.1103/PRXQuantum.3.030304) distinguishes
explicit constraint penalties from dynamics restricted to the valid
parity sector, and examines modular circuit execution in a redundant
parity architecture.
[Parity Quantum Optimization: Encoding
Constraints](https://doi.org/10.22331/q-2023-03-17-951) develops ways to
express constraints on sums and products of terms in that representation,
including through suitable constraint-preserving interactions.

These architectures identify width, locality and constraint handling as
distinct resources. The [exact support bound](../science/width.md) requires
one common support per field. The [native circuit bound](../science/spare_circuits.md)
allows a rotation circuit to act on every wire. It combines arbitrary
subspace encodings with an independent rotation request for each coordinate.
A fixed number of redundant qubits still leaves the same asymptotic count and
depth costs as minimum width for good codes. Retaining all physical variables
allows single-qubit rotations.

## 4. Mathematical ingredients: quantum influence and classical codes

**Montanaro and Osborne (2010).**
[Quantum Boolean Functions](https://doi.org/10.4086/cjtcs.2010.001)
introduces the analysis of Hermitian involutions using the Pauli
Fourier basis. In its [arXiv version 5, Section 10](https://arxiv.org/html/0810.2435v5),
Definition 66 and Proposition 67 identify total influence with the
Pauli-weighted sum of squared Fourier coefficients; Lemma 68 relates
influence to single-qubit commutators averaged over unitaries. These
definitions and analytic tools are inherited here.

For the normalization $`2^{-k}`$ in the squared Hilbert–Schmidt norm,
one can equivalently sum squared commutators with the three Pauli
operators on each logical qubit. The step specific to the present
problem is to transport those commutators through the isometry,
lower-bound their off-diagonal contribution in the codeword basis by
the Hamming distance, and apply the qubit Bloch-ball inequality for
each codeword. This converts distance of the joint eigenvalue labels
into a simultaneous influence obstruction for the whole operator family.
Neither the definition of influence nor the Pauli commutator identity
is by itself the new contribution.

**Gallager (1962); Sipser and Spielman (1996).**
[Low-density parity-check codes](https://doi.org/10.1109/TIT.1962.1057683)
introduces sparse binary parity-check matrices and establishes code
ensembles with distance proportional to block length.
[Expander codes](https://cs.yale.edu/homes/spielman/Research/expanders.html)
provide classical linear LDPC families with asymptotically positive rate
and relative distance. The existence of such classical codes is
inherited. Taking the parity checks as commuting diagonal penalty
terms gives the codeword span as the exact feasible ground space.
The new resource consequence comes from applying the encoding
obstruction to this family: linear rate and distance imply a linear
average influence even though the original parity constraints have
bounded weight. This does not imply that these classical codes correct
arbitrary quantum errors on the codeword-span subspace.

## 5. Circuit depth and controlled rotations

**Moore and Nilsson (2001).**
[Parallel Quantum Computation and Quantum Codes](https://arxiv.org/abs/quant-ph/9808027)
develops logarithmic-depth parallelization techniques for reversible and
Clifford-type quantum circuits, including code encoding and decoding.
For the upper bound here, a single Pauli parity rotation is implemented
with an elementary balanced CNOT reduction tree, a one-qubit phase
rotation, and the reverse tree. It uses linear two-qubit gate count and
logarithmic depth in the parity weight, without extra qubits. The tree
method is standard; the matching encoding-independent lower orders for
the tunable field family are the point of the comparison.

**Høyer and Špalek (2005).**
[Quantum Fan-out is Powerful](https://doi.org/10.4086/toc.2005.v001a005)
shows that adding an unbounded quantum fan-out primitive to the
circuit model permits shallow parity processing and other arithmetic
operations. This is not the depth model used here: only one- and
two-qubit unitary gates with disjoint two-qubit gates in each layer are
permitted, with no preshared entangled workspace or adaptive measurement.
All-to-all connectivity is allowed, so the lower bound does not rely on
geometric propagation distance. It is important to charge the
implementation of any large fan-out operation instead of treating it
as one native gate.

The depth proof uses causal cones (a standard bounded-fan-in circuit
technique; see, for example, the classical light-cone argument in
[Bravyi, Gosset, and König, 2018](https://arxiv.org/abs/1704.00690))
but needs more than the statement that one output has a
small backwards cone. The logical field rotation can have a dense
Pauli expansion without itself being a single high-weight Pauli
rotation. Instead, a Bell measurement on its Choi state defines a
distribution of Pauli labels. The joint probability of identity labels
and the mean Pauli weight are constrained by independent cells whose
backward cones are disjoint. This links shallow depth to the same
influence obstruction and is meaningful for approximation in the
stated normalized Hilbert–Schmidt metric, not just for exact parity
gates. The [comparison proof](../science/spare_circuits.md)
uses unconditional Bell probabilities and allows approximate joint return
on the code. It charges all bounded-arity layers, including those acting
on workspace.

## 6. One measurement for many bit tests

[Barnum and Knill](https://arxiv.org/abs/quant-ph/0004088v2) proved
near-optimality of a reversal map. For state discrimination, the
pretty-good measurement has success at least the square of optimum.
See [Watrous, Theorem 3.10 and Eqs. (3.49)–(3.60)](https://cs.uwaterloo.ca/~watrous/TQI/TQI.3.pdf)
for the mixed-state version and the treatment of a singular average state.

The [spare-width proof](../science/spare_circuits.md#obtain-one-guess-for-every-relative-bit)
uses this inequality after erasing encoded qubits. Each comparison of two
rotations predicts one relative bit. A single measurement on the remaining
register can predict all these bits with controlled mean error because
grouping its word outcomes implements the corresponding binary pretty-good
measurements on the support. The reference bits still have to be accounted
for. Bounding the resulting list size by code distance gives a dimension
obstruction even for incompatible individual tests. The proof repeats the
short discrimination inequality to make its assumptions explicit.

## Scope of the lower bounds

For good codes with a fixed number of extra persistent qubits, the mean
two-qubit count is at least linear and a nonvanishing fraction of
independent requests require logarithmic depth at the stated accuracy.
A known weighted sum can have cancellations or share intermediate
computations. The results leave such compilation, changes of encoding
between requests, a fixed classical optimization task and simulation
using adaptive measurement or discarded workspace open.
