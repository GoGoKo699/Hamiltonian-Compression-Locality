# Native field rotations with spare encoded qubits

Even **one** spare qubit breaks the trace argument at [minimum width](gates.md). Consider the even-parity code on three bits, with four codewords stored as the corresponding basis states. On the code, the following product of one-qubit gates implements a field rotation exactly.

```math
W=Z_1Z_2Z_3 e^{-i\theta Z_1}.
```

Its trace on the eight-dimensional space vanishes because the second and third factors are traceless. Accuracy on half that space leaves the other half free to cancel the trace. The [support bound](width.md) also leaves a gap. A product of single-qubit gates can touch every wire at zero two-qubit cost.

We address both issues by **comparing two inexpensive rotations**. We can choose a few reference rotations so each comparison has appreciable trace and reveals a relative code bit. Erasing some encoded wires then tests how much information those comparisons carry. The proof uses these comparisons and measurements only to bound costs.

## Register and accuracy

Use the [binary code and circuit model](model.md) with $`K=2^k`$ codewords and minimum distance $`d`$. Fix any orthonormal states $`|\phi_x\rangle`$ representing the words on $`m=k+s`$ persistent qubits. Write $`\Pi`$ for their joint span projector and $`\alpha=K/2^m=2^{-s}`$. Each target acts on that span by

```math
T_i|\phi_x\rangle
=e^{-i\theta(-1)^{x_i}}|\phi_x\rangle .
```

The angle satisfies $`0\lt\theta\lt\pi/2`$. The same encoding serves all requests. The full circuit $`C_i`$ uses arbitrary one- and two-qubit unitaries. Count every two-qubit gate and each layer of disjoint two-qubit gates, including operations on transient workspace.

Pad the circuits by idle wires and let $`J`$ append a common pure product state on the transient qubits. Local basis changes are free, and a circuit required to work for every dirty input must also work on this product input. Let $`V_i=C_iJ`$. Choose an overall phase for each circuit so that

```math
\|(V_i-JT_i)\Pi\|_F\le\delta\sqrt K.
```

Here $`\|\cdot\|_F`$ is the ordinary Frobenius norm. This root-mean-square vector error on the encoded columns includes the workspace in the desired returned state. It permits small joint error and arbitrary behavior outside the encoded space. At $`s=0`$ with exact return it reduces to the [normalized Hilbert–Schmidt condition](model.md#native-circuit-model). A data-only guarantee after discarding the workspace is a different assumption. The theorem allows neither free entangled resources nor adaptive measurements.

## Theorem 4

Set $`\rho=d/n`$, $`b=\lfloor d/4\rfloor`$ and take $`0\le\delta\lt\cos\theta`$ with

```math
\xi=\sin^2\theta\sqrt{3\rho/32}-2\delta>0.
```

Define

```math
\gamma=\tfrac12\alpha(\cos\theta-\delta)^2,
\qquad h=-2\ln\gamma,
```

```math
R=\frac{m\alpha\xi^2}{h(s+1+1/\gamma)}.
```

Let $`g`$ be the $`(b+1)`$-st **largest** two-qubit gate count across the fields, and $`D`$ the corresponding order statistic for depth. Then

```math
\boxed{2g+1\ge R,\qquad (2^{2D}+1)^2\ge R.}
```

Each bound holds for at least $`b+1`$ fields. The sets can differ. For a good code family and fixed $`s`$, fixed angle and sufficiently small constant error, $`R=\Theta(n)`$. Thus a constant fraction require linear gate count and a constant fraction require logarithmic depth. Padding the [affine parity trees](gates.md#matching-construction-in-order) with idle spare wires attains both mean orders for linear codes.

### Choose references within the inexpensive fields

For the gate proof retain a set $`S`$ of the $`n-b`$ fields with lowest count. For the depth proof start over with the $`n-b`$ fields of least depth. Break ties arbitrarily. In each proof the reference circuits also belong to $`S`$.

Use the normalized trace $`\tau_m=2^{-m}\mathrm{Tr}`$ on the persistent input. Give rectangular maps the inner product $`\langle V,W\rangle=\tau_m(V^\dagger W)`$. The $`V_i`$ and $`J\Pi/\sqrt\alpha`$ are unit vectors. The real part of each ideal diagonal phase is $`\cos\theta`$. Cauchy–Schwarz applied to the encoded columns therefore gives

```math
\mathrm{Re}\,\langle J\Pi/\sqrt\alpha,V_i\rangle
\ge\sqrt\alpha(\cos\theta-\delta)=\sqrt{2\gamma}.
```

Choose a maximal collection of $`L`$ references in $`S`$ with pairwise absolute inner products below $`\gamma`$. Projecting their sum onto the common unit vector and expanding its squared norm gives

```math
2\gamma L^2\le L+\gamma L(L-1).
```

In particular $`L\le 1/\gamma`$. By maximality each $`i\in S`$ has a reference $`a=a(i)`$ with

```math
\begin{aligned}
A_i&=V_a^\dagger V_i=J^\dagger C_a^\dagger C_i J,\\
|\tau_m(A_i)|&\ge\gamma .
\end{aligned}
```

A reference can be paired with itself. Define $`z_i(x)=x_i\oplus x_a`$ and $`H_i=(A_i+A_i^\dagger)/2`$. In the encoded basis the real part of $`T_a^\dagger T_i`$ has eigenvalues

```math
\lambda_i(x)=
\begin{cases}
1 & z_i(x)=0,\\
\cos(2\theta) & z_i(x)=1 .
\end{cases}
```

Write $`\Lambda_i`$ for that diagonal operator. Then

```math
\|(H_i-\Lambda_i)\Pi\|_F\le 2\delta\sqrt K.
```

Indeed replacing $`V_i\Pi`$ by $`JT_i\Pi`$ costs at most $`\delta\sqrt K`$ even after the contraction $`V_a^\dagger`$. For the other factor, apply $`V_a^\dagger`$ to its own error and use $`V_a^\dagger V_a=I`$. Right multiplication on the code by $`T_a^\dagger`$ yields the same bound for $`(V_a^\dagger J-T_a^\dagger)\Pi`$. Interchanging the two indices controls the adjoint comparison. Averaging gives the claim.

### Bound the comparison influence

Use the [Pauli expansion](model.md) on all $`m`$ persistent qubits. Taking the Hermitian part takes real parts of the coefficients, so $`\mathcal I(H_i)\le\mathcal I(A_i)`$.

Apply $`C_a^\dagger C_i`$ to halves of $`m`$ independent Bell pairs with product ancillas. Measure the data-reference pairs in the Bell basis. In an ancillary output basis containing the input vector, the joint probability of Pauli label $`P`$ and returning that vector equals $`|\tau_m(P^\dagger A_i)|^2`$. Summing over ancillary outputs can only increase each probability. The unconditional expected weight therefore dominates $`\mathcal I(A_i)`$, and the unconditional probability $`q`$ of all identity labels satisfies $`q\ge\gamma^2`$. This argument avoids conditioning on a return event.

In the count proof, each interaction component contains at most $`2g+1`$ data wires. Components have independent outcomes because their inputs are independent. If component $`j`$ has zero weight with probability $`q_j`$, its expected weight is at most $`(2g+1)(1-q_j)`$. Use $`\prod_j q_j=q`$ and $`\sum_j(1-q_j)\le-\ln q`$.

In the depth proof, the [backward-cone coloring](depth.md#independence-from-bounded-backward-light-cones) applies directly to the unconditional Bell outcomes. With at most $`2D`$ layers there are at most $`(2^{2D}+1)^2`$ classes. Within each class the indicators are independent and sum to at most $`-\ln q`$ in expectation.

Consequently $`I_*=\max_{i\in S}\mathcal I(A_i)`$ obeys the applicable bound

```math
\begin{aligned}
 I_* &\le h(2g+1) &&\text{for count},\\
 I_* &\le h(2^{2D}+1)^2 &&\text{for depth}.
\end{aligned}
```

### Erasure turns small influence into readable bits

Put $`t=s+L+1`$. If $`t>m`$, then $`s+1+1/\gamma>m`$ and $`R\lt 1`$ since $`h\ge 2\ln 2`$. Both conclusions already hold. Otherwise choose a uniformly random set $`B`$ of $`t`$ persistent wires to erase. The projection

```math
\mathcal E_B(H)=I_B\otimes 2^{-t}\mathrm{Tr}_B(H)
```

retains exactly the Pauli strings disjoint from $`B`$. A weight-$`w`$ string is hit with probability at most $`tw/m`$. Orthogonality gives

```math
\mathbb E_B\|H_i-\mathcal E_B(H_i)\|_2^2
\le t I_*/m ,
```

using normalized trace on all $`m`$ wires. Restriction to encoded columns and normalization by $`K`$ increase the squared bound by at most $`1/\alpha`$.

Measure the surviving observable on a uniform unknown encoded word after erasure. Declare bit zero for an outcome at least $`\cos^2\theta`$ and one otherwise. The threshold is midway between the two ideal values. Every wrong outcome differs from the ideal value by at least $`\sin^2\theta`$. The spectral second moment on each word equals the squared vector error against that ideal value. The root-mean-square triangle inequality therefore bounds the average bit error over words and erasures by

```math
e=\frac{(2\delta+\sqrt{tI_*/(m\alpha)})^2}
{\sin^4\theta}.
```

The measurements for different bits may be incompatible.

### Obtain one guess for every relative bit

For fixed $`B`$ write $`\sigma_x`$ for the reduced state of word $`x`$, $`R_x=\sigma_x/K`$ and $`\Omega=\sum_x R_x`$. Use the pretty-good measurement with effects

```math
M_y=\Omega^{-1/2}R_y\Omega^{-1/2}
```

on the support of the average state, completed arbitrarily on the kernel. It returns one word $`y`$. For every $`i`$, grouping outcomes according to $`z_i(y)`$ gives the pretty-good measurement of the corresponding binary ensemble on this support, by linearity in $`R_y`$.

The [Barnum–Knill bound](../references/RELATED_WORK.md#6-one-measurement-for-many-bit-tests) gives at most twice the optimum binary error. To see this, denote the two subnormalized states by $`B_j`$, their sum by $`Q`$, and any binary measurement on its support by $`F_j`$. Apply Hilbert–Schmidt Cauchy–Schwarz to the two lists

```math
X_j=Q^{-1/4}B_j Q^{-1/4},
\qquad Y_j=Q^{1/4}F_j Q^{1/4}.
```

Their inner product is the measurement success. The sum of $`\mathrm{Tr}(X_j^2)`$ is pretty-good success. Since $`0\le F_j\le I`$,

```math
\begin{aligned}
\mathrm{Tr}(Y_j^2)
&=\mathrm{Tr}(F_j Q^{1/2}F_j Q^{1/2})\\
&\le\mathrm{Tr}(F_j Q).
\end{aligned}
```

The right sides sum to one. Thus pretty-good success is at least the square of any test's success, which proves the error bound. Applying it to each threshold test and then averaging over erasures gives

```math
\begin{aligned}
N(x,y)&=\sum_{i\in S}[z_i(x)\ne z_i(y)],\\
\mathbb E N(x,y)&\le 2ne.
\end{aligned}
```

Here each bracket counts one disagreement. The expectation includes the erased set, the input word and the measurement outcome.

### A dimension limit for the candidate list

For fixed $`y`$, list all $`x`$ with $`N(x,y)\lt(d-b)/2`$. Fixing the $`L`$ reference bits of $`x`$ turns the predictions $`z_i(y)`$ into predictions for $`x_i`$ on $`S`$. Two words in the list with those same reference bits would differ on fewer than $`d-b`$ retained positions and at most $`b`$ others. Distance rules this out. Each list has size at most $`2^L`$.

On the surviving $`m-t`$ qubits, even an arbitrary measurement with one such list per outcome has success probability bounded by

```math
\Pr[x\text{ listed}]
\le \frac{2^L}{K}\sum_y\mathrm{Tr}(M_y)
=\frac{2^{L+m-t}}{K}=\tfrac12.
```

Indeed each listed state satisfies $`\sigma_x\le I`$. This explains the extra $`L`$ erasures needed to account for the unknown reference bits. A list miss costs at least $`(d-b)/2`$ disagreements, so

```math
2ne\ge \mathbb E N(x,y)
\ge (d-b)/4\ge 3d/16.
```

Hence $`e\ge 3\rho/32`$. Solving the error inequality with $`\xi>0`$ gives $`I_*\ge m\alpha\xi^2/t`$. Use $`t\le s+1+1/\gamma`$ and the applicable circuit bound to finish the proof. Only the code size and distance were needed for the converse.

### Why the reference bits matter

Take the four words $`x=(a,a,b,b)`$ and encode them as $`|a\oplus b,a,0\rangle`$. Use the first coordinate as a single reference. The relative bits are $`(0,0,a\oplus b,a\oplus b)`$. Erase the second and third wires. The surviving parity determines all four relative bits perfectly while leaving two possible words. After erasing all three wires, a random word guess is right with probability $`1/4`$, while its relative bits are all right with probability $`1/2`$. The list bound attains equality here.

## Growing spare width

For good codes with fixed angle and fixed positive margins in the error conditions, $`h=\Theta(s+1)`$ and $`s+1+1/\gamma=\Theta(2^s)`$. Since $`m\ge k=\Omega(n)`$, the order statistics satisfy

```math
1+g=\Omega\!\left(\frac{n}{4^s(s+1)}\right),
```

```math
D\ge\frac{\log_2 n-2s-\log_2(s+1)}4-O(1).
```

For example, at $`s\le(1/2-\eta)\log_2 n`$ with fixed $`0\lt\eta\lt 1/2`$, logarithmic mean depth remains necessary and sufficient for linear codes. The count bound weakens with increasing $`s`$. Where $`R\le 1`$ the finite inequalities impose no additional cost. At $`m=n`$ the original computational encoding gives zero two-qubit cost. The sharp interpolation in width remains open.
