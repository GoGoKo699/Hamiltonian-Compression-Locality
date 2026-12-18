# Native two-qubit gate cost

The influence theorem becomes a circuit lower bound because the requested field evolution is a rotation of a Hermitian involution, not an arbitrary large-influence unitary.

## Robust average gate-count theorem

Fix $`0\lt \theta\lt \pi/2`$ and a uniform normalized Hilbert–Schmidt error tolerance $`0\le\delta\lt \cos\theta`$. Suppose each $`U_i(\theta)=e^{-i\theta O_i}`$ is implemented by a data unitary $`W_i`$ within this tolerance using $`g_i`$ two-qubit gates in the [native model](model.md). Write $`(x)_+=\max\{0,x\}`$.

**Theorem 2.** The mean gate count over independently requested fields satisfies

```math
\boxed{
 1+\frac1n\sum_{i=1}^n g_i
 \ge
 \frac{k\bigl(\sin\theta\sqrt{d/n}-\delta\bigr)_+^2}
 {-2\ln(\cos\theta-\delta)}.
}
```

In particular, if $`k,d=\Omega(n)`$ and $`\delta`$ is smaller than both $`\cos\theta`$ and $`\sin\theta\sqrt{d/n}`$ by a fixed margin, then the average native gate count is $`\Omega(n)`$. The original n-qubit rotation is one one-qubit gate and no two-qubit gates.

### The interaction graph

Form a graph on all circuit wires, with an edge for any two-qubit gate applied during the circuit. Multiple uses of the same pair need only one graph edge, but all are charged to $`g_i`$. With no gates between components, the global circuit is a tensor product of component circuits.

To see the implications of exact ancillary return, choose product input states for all allowed ancillas. A component contains some subset of the data and ancillary wires. Its unitary maps that data tensor the fixed input ancilla vector into the same data space tensor the returned ancilla vector, for every data input. The induced map on that component’s data preserves inner products and is therefore unitary on the data subsystem of equal dimension. A component with no data contributes at most a phase. Consequently,

```math
 W_i=\bigotimes_a W_{i,a}
```

up to an overall phase. Every data component has at most $`g_i+1`$ data qubits, because a connected component of wires with $`e`$ distinct edges has at most $`e+1`$ vertices and $`e\le g_i`$. This argument includes all ancilla wires and requires no restriction on their number apart from the stated resource model.

### Trace overlap limits the extensive influence of independent components

For a component unitary $`W_{i,a}`$, let $`q_a=|\tau_a(W_{i,a})|^2`$, with the normalized trace on that component. This is the squared coefficient of its identity Pauli. Since the other strings have weight at most its number $`k_a`$ of data qubits,

```math
\mathcal I(W_{i,a})\le k_a(1-q_a)\le(g_i+1)(1-q_a).
```

For tensor products of unitaries the squared Pauli coefficients form product probability distributions. Their weight is additive, so influences add, and the global identity coefficient squared is $`q=\prod_a q_a=|\tau(W_i)|^2`$. The elementary inequality $`1-q_a\le-\ln q_a`$ then gives, when $`q>0`$,

```math
\mathcal I(W_i)
\le (g_i+1)\sum_a(1-q_a)
\le (g_i+1)(-\ln q).
```

The trace of the target rotation obeys

```math
|\tau(U_i)|^2=\cos^2\theta+\sin^2\theta\,\tau(O_i)^2
\ge\cos^2\theta,
```

because $`O_i`$ is Hermitian and $`\tau(O_i)`$ is real. By Cauchy–Schwarz, $`|\tau(W_i-U_i)|\le\delta`$. Hence

```math
q\ge(\cos\theta-\delta)^2>0.
```

This positive trace-overlap condition matters: without it, a product of one-qubit nonidentity Paulis can have maximal influence and zero two-qubit gates.

### Transfer influence to the approximation

The function $`\sqrt{\mathcal I(A)}`$ is a weighted Euclidean seminorm on Pauli coefficient vectors and thus satisfies the triangle inequality. Since every coefficient weight is at most $`k`$,

```math
\sqrt{\mathcal I(W_i-U_i)}\le\sqrt k\,\delta.
```

The identity term in the target rotation has zero influence, so $`\mathcal I(U_i)=\sin^2\theta\mathcal I(O_i)`$. This implies

```math
\mathcal I(W_i)\ge
\bigl(\sin\theta\sqrt{\mathcal I(O_i)}-\sqrt k\,\delta\bigr)_+^2.
```

Combining the two estimates gives the following *per-field* bound:

```math
g_i+1\ge
\frac{\bigl(\sin\theta\sqrt{\mathcal I(O_i)}-\sqrt k\,\delta\bigr)_+^2}
     {-2\ln(\cos\theta-\delta)}.
```

On nonnegative real inputs the function $`f(x)=(a\sqrt x-b)_+^2`$ is convex and nondecreasing for $`a,b\ge0`$. For $`a>0`$, below the threshold $`(b/a)^2`$ it is zero and above the threshold its derivative is $`a^2-ab/\sqrt{x}`$, nonnegative and nondecreasing. The derivative agrees at the threshold when $`b>0`$; when $`b=0`$ the function is linear. Jensen’s inequality and [Theorem 1](influence.md) now prove the displayed average bound.

## Exact gate-count sharpening

Error-free implementations have a simpler, sharper constant:

```math
\frac1n\sum_{i=1}^n g_i\ge \frac{kd}{n}-1.
```

For a nontrivial $`O_i`$, the target $`U_i`$ has precisely two distinct eigenvalues $`e^{-i\theta},e^{i\theta}`$, whose ratio is not −1 in the stated open angle range. It cannot factor as a tensor product of two nonscalar unitaries. To prove this, choose two distinct eigenvalues from each putative factor. Dividing the four resulting product eigenvalues by one of them produces ratios $`1,r,s,rs`$ with both $`r,s\ne1`$. If those four quantities have at most two distinct values, necessarily $`r=s=-1`$. That would make the target eigenvalues antipodal, contrary to the angle assumption.

The connected-component factorization above therefore places every nontrivial action of an exact target in a single circuit component. A scalar target has zero influence. Otherwise that component contains every nonidentity factor of every nonzero coefficient of $`O_i=(\cos\theta I-U_i)/(i\sin\theta)`$. Its size is at least $`\deg(O_i)`$, and thus $`g_i+1\ge\deg(O_i)\ge\mathcal I(O_i)`$. Sum over all fields and apply Theorem 1. This reasoning bounds even circuits that use arbitrary two-qubit unitaries, not just a chosen entangling gate family.

## Matching construction in order

For a linear binary code choose any full-rank generator matrix $`G\in\mathbb F_2^{k\times n}`$ and the affine computational encoding

```math
V_G|u\rangle=|uG\rangle.
```

Every compressed field is a parity string,

```math
O_i=\bigotimes_{j=1}^k Z^{G_{ji}}.
```

If its weight is $`s\ge1`$, compute the parity of its support into one of its data wires by a CNOT tree using $`s-1`$ gates, apply $`e^{-i\theta Z}`$ on that wire, and uncompute using another $`s-1`$ CNOT gates. This is an exact implementation on arbitrary superpositions. The tree uses its own support wires as temporary targets (which are restored by inverse gates), so no clean workspace is needed. Pairwise disjoint combination steps yield two-qubit depth at most $`2\lceil\log_2 s\rceil`$ with unrestricted connectivity. The weight-zero case is an overall phase.

Thus every field uses at most $`2(k-1)`$ two-qubit gates. For good codes this matches the order of the lower bound on the average, though the constants are not asserted optimal. The corresponding logarithmic depth matches the order of the [depth lower bound](depth.md).

These resource statements concern separately requested field rotations with a fixed encoding. They do not lower-bound one jointly synthesized evolution of a known weighted sum, a sequence with amortized representation changes or shared computation, or a compiler that preserves only a particular optimization answer.
