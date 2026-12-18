# Spare width versus support-local fields

The arbitrary-basis influence, gate-count and depth results use **maximal** compression to exactly $`k`$ data qubits. Here we allow a larger encoded register of $`m\ge k`$ qubits and prove a different bound on the support sizes of deterministic field observables.

## Larger encoded register

For each $`x\in C`$, assign an orthonormal state $`|\phi_x\rangle`$ on $`m`$ qubits, with no basis, locality or product-form assumption. For each physical bit $`i`$, suppose an encoded Hermitian observable $`F_i`$ has a single prescribed support $`S_i\subseteq\{1,\ldots,m\}`$ and satisfies

```math
F_i|\phi_x\rangle=(-1)^{x_i}|\phi_x\rangle
\qquad\text{for every }x\in C.
```

The action outside the encoded manifold is irrelevant. Let $`s_i=|S_i|`$ and $`\overline s=n^{-1}\sum_i s_i`$.

The single-support hypothesis means $`F_i`$ acts trivially outside $`S_i`$. Merely bounding the Pauli degree of a sum of terms on many different supports would not meet this hypothesis.

## Width–support theorem

**Theorem 3.** The support sizes satisfy

```math
\boxed{
\overline s\ge\frac{dm}{n(m-k+1)}.
}
```

In particular, if every field has support size at most $`w`$, then

```math
\boxed{w\ge\frac{dm}{n(m-k+1)}.}
```

### Proof

Set $`r=m-k+1`$. Consider erasing a uniformly random set $`E`$ of $`r`$ positions of the encoded register. A fixed position belongs to $`E`$ with probability $`r/m`$. By a union bound, the chance that the support of field $`i`$ is affected is at most $`s_i r/m`$ (an upper bound still valid when greater than one). The expected number of affected fields is at most

```math
\frac r m\sum_i s_i.
```

Suppose this number were less than $`d`$. Some erasure would then affect fewer than $`d`$ fields. Choose such an erasure and consider the reduced state of each encoded codeword on the unerased positions, of which exactly $`m-r=k-1`$ remain.

Any distinct codewords differ in at least $`d`$ physical bits. Since fewer than $`d`$ fields were affected, some differing bit has a support wholly outside the erasure. The corresponding observable on the remaining register still has deterministic and opposite eigenvalues for those two reduced states.

For clarity, if a pure state is an eigenvector of $`F_i=F_{i,S_i}\otimes I`$ with eigenvalue +1 (respectively −1), then its reduced state outside the erasure is supported in the corresponding +1 (respectively −1) eigenspace of the same surviving observable. This follows either by applying the spectral projector before tracing or by the Schmidt decomposition across erased and unerased parts. The two eigenspaces of a Hermitian operator are orthogonal. Consequently the reduced states of every distinct pair of codewords have orthogonal supports.

There are $`2^k`$ nonzero mutually orthogonal reduced states, but the remaining Hilbert-space dimension is $`2^{k-1}`$, a contradiction. Therefore $`(r/m)\sum_i s_i\ge d`$, proving the theorem.

## Consequences and limitations

At maximal width $`m=k`$, the average single-support size is at least $`kd/n`$, consistent with [Theorem 1](influence.md). With $`m=k+a`$ for $`a\ge0`$ spare qubits, the bound reads

```math
 w\ge\frac{d(k+a)}{n(a+1)}.
```

For a good code family, maintaining a fixed upper bound on $`w`$ requires $`a=\Omega(n)`$: indeed $`a+1\ge (d/n)k/w`$. Conversely, the original width $`m=n`$ admits one-qubit field observables by choosing $`|\phi_x\rangle=|x\rangle`$. These facts yield a sharp order-of-growth distinction between maximal compression and bounded-support field access, but not an optimal tradeoff for every intermediate width.

The theorem is exact and information-theoretic. It is **not** an approximate-error theorem for $`F_i`$, a lower bound for arbitrary Pauli-degree-limited sums in the larger register, or a claim that the maximal-compression circuit theorem also holds unchanged when persistent extra encoded data qubits are available. Returned transient gate ancillas and persistent encoded width are distinct resources.
