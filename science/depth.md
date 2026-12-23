# Two-qubit depth obstruction

The exact codeword manifold can contain enough classical redundancy to force not only an extensive gate cost, but also logarithmic entangling depth after maximal compression. The proof below continues to allow all-to-all connectivity, arbitrary one-qubit and two-qubit gates, and [ancillas that are returned exactly](model.md#native-circuit-model).

## A light-cone bound on the influence of a circuit unitary

Let a unitary $`W`$ on the $`k`$ data qubits be realized by a circuit with $`D\ge0`$ two-qubit layers and exact ancillary return. Let

```math
q=|\tau(W)|^2>0.
```

**Lemma.** In this circuit model,

```math
\boxed{\mathcal I(W)\le(2^D+1)^2(-\ln q).}
```

### Pauli coefficients as Bell-measurement probabilities

Prepare each data qubit maximally entangled with its own reference qubit and all ancillary input wires in product states as permitted by the circuit model. Apply the circuit to the data and ancillary wires, leaving the references untouched. Exact return of ancillary wires and exact data unitarity leave the data–reference system in the Choi state of $`W`$:

```math
|W\rangle=(W\otimes I)|\Phi\rangle,\qquad
|\Phi\rangle=2^{-k/2}\sum_{z\in\{0,1\}^k}|z\rangle|z\rangle.
```

The vectors $`|P\rangle=(P\otimes I)|\Phi\rangle`$ as $`P\in\mathcal P_k`$ vary form the product Bell basis, and

```math
|\langle P|W\rangle|^2=|\tau(P^\dagger W)|^2.
```

A Bell measurement on each data-reference pair therefore samples a random Pauli string with these probabilities. Let $`X_j`$ indicate that the outcome for pair $`j`$ is nonidentity. If $`p_j=\Pr(X_j=1)`$, then

```math
\mathcal I(W)=\sum_{j=1}^k p_j,\qquad
q=\Pr(X_1=\cdots=X_k=0).
```

This Choi-state experiment is a proof device, not an additional resource or operation in the field-rotation circuit.

### Independence from bounded backward light cones

Group each data–reference input pair as one initial cell, and each ancillary wire as its own cell. The initial state is a product over these cells. A single data output wire has at most $`2^D`$ input wires in its backward causal cone: a two-qubit layer can at most double the number of wires, and arbitrary one-qubit operations do not enlarge it. The Bell measurement also touches the corresponding untouched reference wire, so its outcome projectors have backward support on at most

```math
L=2^D+1
```

initial cells. Conversely, each initial cell can affect at most $`2^D`$ final data wires through the circuit and at most one reference wire. Therefore it participates in at most $`L`$ of the measurement light cones.

Build a graph whose vertices are the data-reference pair outcomes, with two outcomes adjacent if their backward light cones intersect in an input cell. Each vertex's cone touches at most $`L`$ cells, each shared with at most $`L`$ vertices including itself. Thus the graph's maximum degree is at most $`L^2-1`$, and a greedy coloring uses at most $`L^2`$ classes.

Within one color class $`S`$, the pulled-back outcome projectors are supported on disjoint initial cells. A joint probability is the expectation of their product in the initial product state, and it factors into the individual expectations. Thus the indicators are jointly independent in each color class, even though different classes need not be independent.

The global all-identity event implies the all-identity event on each class. Hence for every nonempty class,

```math
q\le\Pr(X_j=0\text{ for all }j\in S)
=\prod_{j\in S}(1-p_j).
```

Taking negative logarithms and using $`p_j\le-\ln(1-p_j)`$ gives

```math
\sum_{j\in S}p_j\le -\ln q.
```

Sum over the at most $`L^2`$ classes to prove the lemma. In particular the dependence is on entangling depth rather than the number of additional ancillary wires. Product ancillary inputs are essential to the independence argument; arbitrary dirty inputs are covered because the exact-return model must work also on the selected product input.

## Application to individual field rotations

The target field rotations have trace overlap bounded away from zero. As in [gates.md](gates.md), for fixed $`0\lt \theta\lt \pi/2`$ and normalized Hilbert–Schmidt tolerance $`\delta\lt \cos\theta`$,

```math
|\tau(W_i)|^2\ge(\cos\theta-\delta)^2,
\qquad
\mathcal I(W_i)\ge
\bigl(\sin\theta\sqrt{\mathcal I(O_i)}-\sqrt k\,\delta\bigr)_+^2.
```

Let $`D_i`$ be the two-qubit depth of the independently requested field circuit. The lemma yields

```math
\boxed{
(2^{D_i}+1)^2\ge
\frac{\bigl(\sin\theta\sqrt{\mathcal I(O_i)}-\sqrt k\,\delta\bigr)_+^2}
     {-2\ln(\cos\theta-\delta)}.
}
```

Write $`\rho=d/n`$. Suppose $`\delta\lt \sin\theta\sqrt\rho`$, and choose any $`t`$ with $`(\delta/\sin\theta)^2\lt t\lt \rho`$. The fraction bound following [Theorem 1](influence.md) gives at least $`(\rho-t)/(1-t)`$ of the fields with $`\mathcal I(O_i)\ge tk`$. Every one of these satisfies

```math
(2^{D_i}+1)^2\ge A_t k,\qquad
A_t=\frac{(\sin\theta\sqrt t-\delta)^2}
         {-2\ln(\cos\theta-\delta)}>0.
```

In particular, when $`A_t k`$ is sufficiently large,

```math
 D_i\ge \log_2(\sqrt{A_t k}-1)
      =\tfrac12\log_2 k-O(1).
```

For a good code family, choose fixed angle, accuracy and threshold separated by the margins above uniformly in the family. A constant fraction of the original one-qubit controls then demand logarithmic two-qubit depth after exact-width compression. The average depth is also $`\Omega(\log n)`$.

The [affine parity-tree construction](gates.md#matching-construction-in-order) uses $`O(\log n)`$ two-qubit depth for every field and exact rotation. The lower and upper orders consequently match on good codes with unrestricted connectivity. No optimal leading factor is claimed; in particular, the factor one-half comes from the cone-intersection coloring estimate. Restricted hardware connectivity can only make the necessary depth at least this large, while the balanced-tree upper bound may no longer be realizable.

The [comparison proof](spare_circuits.md#bound-the-comparison-influence) extends the Bell measurement argument to a larger register with approximate joint return. Adaptive measurements, free shared entanglement, discarded workspace and jointly compiled multi-field dynamics need separate analysis.
