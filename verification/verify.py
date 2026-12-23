"""Deterministic finite-dimensional checks for the compression results.

Analytical results apply to all encodings in their stated models. These tests
check identities and representative finite examples, not the universal proofs.
"""

from __future__ import annotations

from dataclasses import dataclass
from itertools import combinations, product
from math import ceil, log, log2, pi, sin, cos, sqrt

import numpy as np


ATOL = 2e-10
SEED = 20261218
I = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z = np.diag([1, -1]).astype(complex)
PAULIS = (I, X, Y, Z)
CNOT = np.array(
    [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 0, 1], [0, 0, 1, 0]],
    dtype=complex,
)


def eq(a, b, atol=ATOL):
    np.testing.assert_allclose(a, b, atol=atol, rtol=1e-10)


def le(a, b, atol=ATOL):
    assert a <= b + atol, f"inequality failed: {a:.12g} > {b:.12g}"


def hs2(A):
    return float(np.vdot(A, A).real / A.shape[0])


def kron_all(items):
    result = np.ones((1, 1), dtype=complex)
    for item in items:
        result = np.kron(result, item)
    return result


def pauli_basis(k):
    labels = list(product(range(4), repeat=k))
    basis = np.array([kron_all(PAULIS[a] for a in p) for p in labels])
    weights = np.array([sum(a != 0 for a in p) for p in labels])
    return basis, weights


def coeffs(A, basis):
    return np.einsum("pij,ij->p", basis.conj(), A) / A.shape[0]


def influence(A, basis, weights):
    a = coeffs(A, basis)
    return float(np.sum(weights * abs(a) ** 2))


def one_pauli(k, j, p):
    return kron_all(PAULIS[p] if i == j else I for i in range(k))


def haar(rng, size):
    raw = rng.normal(size=(size, size)) + 1j * rng.normal(size=(size, size))
    q, r = np.linalg.qr(raw)
    phase = np.diag(r) / abs(np.diag(r))
    return q * phase[np.newaxis, :]


def apply_gate(U, gate, qubits, k):
    """Left multiply U by a gate on the ordered target list."""
    qubits = tuple(qubits)
    axes = qubits + tuple(j for j in range(k) if j not in qubits) + (k,)
    dims = (2,) * k + (2**k,)
    arranged = U.reshape(dims).transpose(axes)
    changed = (gate @ arranged.reshape(2 ** len(qubits), -1)).reshape(
        arranged.shape
    )
    return changed.transpose(np.argsort(axes)).reshape(2**k, 2**k)


def rotation(P, theta):
    """exp(-i theta P), where P is a Hermitian involution."""
    return cos(theta) * np.eye(P.shape[0]) - 1j * sin(theta) * P


@dataclass(frozen=True)
class HammingExample:
    H: np.ndarray
    G: np.ndarray
    words: np.ndarray
    fields: tuple[np.ndarray, ...]
    d: int


def hamming_example():
    H = np.array(
        [[1, 0, 1, 0, 1, 0, 1],
         [0, 1, 1, 0, 0, 1, 1],
         [0, 0, 0, 1, 1, 1, 1]],
        dtype=np.int64,
    )
    G = np.array(
        [[0, 0, 1, 0, 1, 1, 0],
         [0, 0, 1, 1, 0, 0, 1],
         [0, 1, 0, 0, 1, 0, 1],
         [1, 0, 0, 0, 0, 1, 1]],
        dtype=np.int64,
    )
    universe = np.array(list(product((0, 1), repeat=7)))
    C = universe[np.all(universe @ H.T % 2 == 0, axis=1)]
    assert len(C) == 16
    messages = np.array(list(product((0, 1), repeat=4)))
    words = messages @ G % 2
    assert set(map(tuple, words)) == set(map(tuple, C))
    assert np.all(G @ H.T % 2 == 0)
    dist = np.sum(words[:, None, :] != words[None, :, :], axis=2)
    d = int(np.min(dist[np.triu_indices(len(words), 1)]))
    assert d == 3
    fields = tuple(np.diag(1 - 2 * words[:, i]).astype(complex) for i in range(7))
    weights = list(map(int, G.sum(axis=0)))
    assert weights == [1, 1, 2, 1, 2, 2, 3]
    assert sum(weights) == 4 * d

    # Finite example of the penalty-manifold ordering, for one set of fields.
    field_strengths = np.array([0.2, -0.3, 0.1, 0.4, -0.2, 0.05, -0.15])
    J = 2 * np.sum(abs(field_strengths)) + 0.5
    violated = np.sum(universe @ H.T % 2, axis=1)
    energies = J * violated + (1 - 2 * universe) @ field_strengths
    assert max(energies[violated == 0]) < min(energies[violated != 0])

    # Erasing one of the four latent qubits affects exactly three physical
    # field supports in this particular generator encoding.
    hits = np.count_nonzero(G, axis=1)
    assert list(hits) == [3, 3, 3, 3]

    print("Hamming [7,4,3]: 16 words, distance 3")
    print("Field weights:", weights, "; summed weight =", sum(weights))
    return HammingExample(H, G, words, fields, d)


def check_influence(ex, rng):
    k, n = 4, 7
    D = 2**k
    basis, weights = pauli_basis(k)
    distances = np.sum(ex.words[:, None, :] != ex.words[None, :, :], axis=2)
    mask = ~np.eye(D, dtype=bool)
    routines = [np.eye(D, dtype=complex)] + [haar(rng, D) for _ in range(5)]
    totals = []

    for V in routines:
        fields = tuple(V.conj().T @ O @ V for O in ex.fields)
        influences = [influence(O, basis, weights) for O in fields]
        totals.append(sum(influences))
        le(k * ex.d, sum(influences))
        for O in fields:
            eq(O @ O, np.eye(D))
            eq(hs2(O), 1)

        # Independently compute both sides of the Pauli commutator identity.
        for O, inf in zip(fields, influences):
            total = 0.0
            for j in range(k):
                for a in (1, 2, 3):
                    P = one_pauli(k, j, a)
                    total += hs2(O @ P - P @ O)
            eq(total, 8 * inf)

        # Code-basis distance identity and joint Bloch-vector bound.
        sum_offdiag = 0.0
        sum_comm = 0.0
        for j in range(k):
            offdiag_j = 0.0
            diagonal_bloch_sq = np.zeros(D)
            for a in (1, 2, 3):
                Q = V @ one_pauli(k, j, a) @ V.conj().T
                diagonal_bloch_sq += abs(np.diag(Q)) ** 2
                offdiag = float(np.sum(abs(Q[mask]) ** 2) / D)
                offdiag_j += offdiag
                lhs = sum(hs2(O @ Q - Q @ O) for O in ex.fields)
                rhs = float(4 * np.sum(distances * abs(Q) ** 2) / D)
                eq(lhs, rhs)
                le(4 * ex.d * offdiag, lhs)
                sum_comm += lhs
            assert np.max(diagonal_bloch_sq) <= 1 + ATOL
            le(2, offdiag_j)
            sum_offdiag += offdiag_j
        eq(sum_comm, 8 * sum(influences))
        le(2 * k, sum_offdiag)

        # Orthogonal degree truncation gives a directly computable error.
        for w in range(k + 1):
            deltas_sq = []
            for O, inf in zip(fields, influences):
                a = coeffs(O, basis)
                kept = weights <= w
                approx = np.einsum("p,pij->ij", a[kept], basis[kept])
                tail = float(np.sum(abs(a[~kept]) ** 2))
                eq(hs2(O - approx), tail)
                deltas_sq.append(tail)
                le(inf, w + (k - w) * tail)
            delta_sq = max(deltas_sq)
            le(k * ex.d, n * (w + (k - w) * delta_sq))
            if delta_sq < 1 - 1e-9:
                le(k * (ex.d / n - delta_sq) / (1 - delta_sq), w)

    eq(totals[0], k * ex.d)
    print("Influence and robustness: exact generator + 5 seeded Haar bases")
    print("Summed influences:", ", ".join(f"{v:.8f}" for v in totals))


def parity_tree(k, support, theta):
    """Balanced all-to-all parity compute, rotate, and uncompute."""
    active = list(support)
    assert len(active) == len(set(active)) and active
    layers = []
    while len(active) > 1:
        targets = []
        layer = []
        for i in range(0, len(active) - 1, 2):
            c, t = active[i:i+2]
            layer.append((c, t))
            targets.append(t)
        if len(active) % 2:
            targets.append(active[-1])
        layers.append(layer)
        active = targets

    U = np.eye(2**k, dtype=complex)
    for layer in layers:
        for c, t in layer:
            U = apply_gate(U, CNOT, (c, t), k)
    U = apply_gate(U, rotation(Z, theta), (active[0],), k)
    for layer in reversed(layers):
        for c, t in reversed(layer):
            U = apply_gate(U, CNOT, (c, t), k)
    return U, layers + list(reversed(layers))


def check_parity_tree():
    count = 0
    for k in range(1, 6):
        for w in range(1, k + 1):
            for support in combinations(range(k), w):
                theta = 0.217  # avoid special angles
                P = kron_all(Z if j in support else I for j in range(k))
                U, layers = parity_tree(k, support, theta)
                eq(U, rotation(P, theta))
                eq(U.conj().T @ U, np.eye(2**k))
                v = sum(len(layer) for layer in layers)
                assert v == 2 * (w - 1)
                assert len(layers) == 2 * ceil(log2(w))
                for layer in layers:
                    flat = [j for pair in layer for j in pair]
                    assert len(flat) == len(set(flat))
                # Conjugating an X probe by the exact parity rotation has
                # a nonzero Pauli component supported on every parity site.
                probe = one_pauli(k, support[0], 1)
                conjugated = U @ probe @ U.conj().T
                # For anticommuting P and probe: U B U† = cos(2t)B - i sin(2t)PB.
                eq(conjugated, cos(2*theta)*probe - 1j*sin(2*theta)*P@probe)
                count += 1
    print(f"Balanced parity tree: {count} nonempty supports (register sizes 1–5)")


def check_robust_gate_bound(ex):
    k, n = 4, 7
    basis, weights = pauli_basis(k)
    theta = pi / 4
    g = []
    deltas = []
    infos = []
    for i, O in enumerate(ex.fields):
        support = np.flatnonzero(ex.G[:, i]).tolist()
        exact, layers = parity_tree(k, support, theta)
        eq(exact, rotation(O, theta))
        gates = sum(len(layer) for layer in layers)
        g.append(gates)
        inf = influence(O, basis, weights)
        infos.append(inf)
        # One-qubit perturbations leave the two-qubit interaction graph intact.
        W = apply_gate(exact, rotation(X, 0.0015*(i+1)), ((i+1) % k,), k)
        delta = sqrt(hs2(W - exact))
        deltas.append(delta)
        IW = influence(W, basis, weights)
        q = abs(np.trace(W) / 2**k) ** 2
        le((cos(theta) - delta)**2, q)
        le(IW, (gates+1) * (-log(q)))
        le(IW, (2**len(layers)+1)**2 * (-2 * log(cos(theta)-delta)))
        le(max(0, sin(theta)*sqrt(inf) - sqrt(k)*delta)**2, IW)
        rhs = max(0, sin(theta)*sqrt(inf) - sqrt(k)*delta)**2 / (
            -2 * log(cos(theta)-delta)
        )
        le(rhs, gates + 1)

    le(k * ex.d - n, sum(g))
    delta = max(deltas)
    rhs = k * max(0, sin(theta)*sqrt(ex.d/n)-delta)**2 / (
        -2 * log(cos(theta)-delta)
    )
    le(rhs, 1 + np.mean(g))
    print(f"Field rotations: total ladder/tree CNOTs {sum(g)}; lower bound {k*ex.d-n}")
    print(f"Approximate gate inequality: max HS error {delta:.8f}, "
          f"lower bound on 1+mean count {rhs:.8f}, actual {1+np.mean(g):.8f}")


def choi_zero(W, sites):
    """Probability of projecting each listed output-reference pair onto Phi+."""
    D = W.shape[0]
    k = int(round(log2(D)))
    # vec(W) groups output bits then reference bits.
    psi = W.reshape((2,) * (2*k)) / sqrt(D)
    remaining = k
    for j in sorted(sites, reverse=True):
        psi = np.trace(psi, axis1=j, axis2=remaining+j) / sqrt(2)
        remaining -= 1
    return float(np.vdot(psi, psi).real)


def backward_cones(k, layers):
    result = []
    for j in range(k):
        cone = {j}
        for layer in reversed(layers):
            for pair in layer:
                if cone.intersection(pair):
                    cone.update(pair)
        result.append(cone | {j})
    return result


def greedy_colors(cones):
    groups = []
    for j, cone in enumerate(cones):
        for group in groups:
            if all(not cone.intersection(cones[t]) for t in group):
                group.append(j)
                break
        else:
            groups.append([j])
    return groups


def components(k, layers):
    parts = [{j} for j in range(k)]
    for layer in layers:
        for a, b in layer:
            A = next(p for p in parts if a in p)
            B = next(p for p in parts if b in p)
            if A is not B:
                merged = A | B
                parts = [p for p in parts if p is not A and p is not B]
                parts.append(merged)
    return [sorted(p) for p in parts]


def random_shallow(rng, k, depth):
    W = np.eye(2**k, dtype=complex)
    layers = []
    # Random single-qubit rotations before, between, and after two-qubit layers.
    for layer_idx in range(depth + 1):
        for site in range(k):
            W = apply_gate(W, rotation(PAULIS[int(rng.integers(1, 4))],
                                       float(rng.uniform(-0.15, 0.15))),
                           (site,), k)
        if layer_idx == depth:
            break
        perm = rng.permutation(k).tolist()
        n_pairs = int(rng.integers(1, k//2 + 1))
        layer = []
        for j in range(n_pairs):
            pair = tuple(perm[2*j:2*j+2])
            P = np.kron(PAULIS[int(rng.integers(1, 4))],
                        PAULIS[int(rng.integers(1, 4))])
            W = apply_gate(W, rotation(P, float(rng.uniform(-0.3, 0.3))), pair, k)
            layer.append(pair)
        layers.append(layer)
    return W, layers


def check_choi_and_depth(rng):
    k = 5
    basis, weights = pauli_basis(k)
    count = 0
    for depth in range(4):
        for _ in range(4):
            W, layers = random_shallow(rng, k, depth)
            eq(W.conj().T @ W, np.eye(2**k))
            a = coeffs(W, basis)
            eq(np.sum(abs(a)**2), 1)
            q = choi_zero(W, range(k))
            eq(q, abs(np.trace(W)/2**k)**2)
            eq(q, abs(a[0])**2)
            assert q > 0

            # Bell-projection formulation of the Pauli influence.
            p0 = [choi_zero(W, [j]) for j in range(k)]
            IW = influence(W, basis, weights)
            eq(IW, sum(1-v for v in p0))
            # Normalized Choi overlap and normalized HS distance.
            V = haar(rng, 2**k)
            jW = W.ravel() / sqrt(2**k)
            jV = V.ravel() / sqrt(2**k)
            eq(np.vdot(jW, jV), np.trace(W.conj().T @ V) / 2**k)
            eq(np.linalg.norm(jW - jV)**2, hs2(W - V))

            # Disconnected circuit components factor their grouped Choi tests.
            parts = components(k, layers)
            comp_q = [choi_zero(W, p) for p in parts]
            eq(np.prod(comp_q), q)
            le(IW, max(map(len, parts)) * sum(1-v for v in comp_q))
            le(IW, max(map(len, parts)) * (-log(q)))
            le(IW, (1 + sum(len(l) for l in layers)) * (-log(q)))

            # Grouped Choi cells share input Bell pairs only if their augmented
            # backwards causal cones intersect.
            cones = backward_cones(k, layers)
            cap = 2**depth + 1
            assert max(map(len, cones)) <= cap
            assert max(sum(j in c for c in cones) for j in range(k)) <= cap
            groups = greedy_colors(cones)
            assert len(groups) <= cap**2
            for group in groups:
                for s, t in combinations(group, 2):
                    assert not cones[s].intersection(cones[t])
                group_q = choi_zero(W, group)
                eq(group_q, np.prod([p0[j] for j in group]))
                le(q, group_q)
                le(sum(1 - p0[j] for j in group), -log(q))
            le(IW, len(groups) * (-log(q)))
            le(IW, cap**2 * (-log(q)))
            count += 1
    print(f"Choi cell probabilities and depth inequality: {count} seeded shallow circuits")


def pretty_good(eta):
    """Use subnormalized states including their actual priors."""
    eq(np.trace(eta.sum(axis=0)), 1)
    values, vectors = np.linalg.eigh(eta.sum(axis=0))
    keep = values > 1e-13
    Q = vectors[:, keep]
    root = (Q / np.sqrt(values[keep])) @ Q.conj().T
    effects = root @ eta @ root
    eq(effects.sum(axis=0), Q @ Q.conj().T)
    eq(effects, effects.conj().transpose(0, 2, 1))
    joint = np.einsum("xij,yji->xy", eta, effects).real
    eq(joint.sum(axis=1), np.trace(eta, axis1=1, axis2=2))
    return effects, joint


def check_discrimination():
    # Erasing two identifying qubits leaves four nonorthogonal signals.
    vectors = np.array([[1, 0], [1, 0], [1, 1], [1, -1]], dtype=float)
    vectors /= np.linalg.norm(vectors, axis=1)[:, None]
    states = np.einsum("xi,xj->xij", vectors, vectors)
    for extension in (np.ones((1, 1)), np.diag([1., 0.])):
        # The second case has a singular average state.
        signals = np.kron(states, extension)
        effects, joint = pretty_good(signals / len(signals))
        eq(np.trace(joint), (1/3 + (1 + 1/sqrt(3))**2 / 4) / 2)
        eq(joint[:2, 2:].sum() + joint[2:, :2].sum(), 1/3)
        # Every binary grouping, including a group of zero prior.
        for mask in product((False, True), repeat=len(states)):
            z = np.array(mask)
            R = np.stack([signals[z == j].sum(axis=0) / 4 for j in (0, 1)])
            binary, _ = pretty_good(R)
            eq(binary[1], effects[z].sum(axis=0))
            p_opt = (1 + np.abs(np.linalg.eigvalsh(R[0]-R[1])).sum()) / 2
            p_group = joint[z[:, None] == z[None, :]].sum()
            le(p_opt**2, p_group)
            le(p_group, p_opt)
    print("Word and binary measurements: 32 groupings, full and singular support")


def check_reference_selection():
    """Different circuit resources discard different expensive fields."""
    words = np.repeat(np.array(list(product((0, 1), repeat=3))), 4, axis=1)
    # The fourth wire starts in |0>. Apply an extra Z on it for half the fields.
    gates = [rotation(one_pauli(4, i//4, 3), pi/4) for i in range(12)]
    for i in range(6, 12):
        gates[i] = gates[i] @ one_pauli(4, 3, 3)
    # Pad the first field with four identity gates in two disjoint layers,
    # and the last with three serial identity gates on the same pair.
    counts = [4] + [0]*10 + [3]
    depths = [2] + [0]*10 + [3]
    gamma = 1/8
    for costs, omitted in [(counts, 0), (depths, 11)]:
        S = np.argsort(costs, kind="stable")[:-1]
        assert omitted not in S
        refs, partners = [], []
        for i in S:
            for a in refs:
                if abs(np.trace(gates[a].conj().T @ gates[i]))/16 >= gamma:
                    break
            else:
                refs.append(i)
                a = i
            partners.append(a)
        assert len(refs) == 2 and set(refs) <= set(S)
        le(len(refs), 1/gamma)
        z = words[:, S] ^ words[:, partners]
        diff = (z[:, None] != z[None, :]).sum(axis=2)
        # Distance four with one omitted field permits one mismatch.
        listed = diff < 1.5
        assert np.max(listed.sum(axis=0)) <= 2**len(refs)
        le(listed.mean(), 0.5)  # t = s + L + 1 = 4 leaves no wires.
    print("Reference selection: separate gate-count and depth subsets")


def check_spare_circuits():
    basis, weights = pauli_basis(3)
    bits = np.array(list(product((0, 1), repeat=3)))
    even = bits.sum(axis=1) % 2 == 0
    angle = pi / 4
    Z1, Z2, Z3 = [one_pauli(3, j, 3) for j in range(3)]
    parity = Z1 @ Z2 @ Z3
    U = rotation(Z1, angle)
    W = parity @ U
    eq(W[:, even], U[:, even])
    eq(np.trace(W), 0)
    pair = W.conj().T @ parity @ rotation(Z2, angle)
    eq(np.trace(pair) / 8, cos(angle)**2)

    # Store (a,a,b,b) as (a XOR b,a,0). The first field is a reference.
    code = bits[:, 2] == 0
    x = bits[code, 1]
    y = bits[code, 0] ^ x
    words = np.column_stack([x, x, y, y])
    z = words ^ words[:, :1]
    eq(z[:, 2], bits[code, 0])
    Ua = rotation(Z2, angle)
    Ub = rotation(Z1 @ Z2, angle)
    J = np.kron(np.eye(8), np.array([[1.], [0.]]))
    # An ancillary X rotation has one angle on code and another off it.
    eps = 0.01
    leak = (np.kron((np.eye(8)+Z3)/2, rotation(X, eps))
            + np.kron((np.eye(8)-Z3)/2, rotation(X, pi/3)))
    Ca = np.kron(Ua, I)
    Cb = leak @ np.kron(Ub, I)
    Va, Vb = Ca @ J, Cb @ J
    delta = np.linalg.norm((Vb-J@Ub)[:, code]) / 2
    eq(delta, 2*sin(eps/2))
    gamma = (cos(angle)-delta)**2 / 4
    A = Va.conj().T @ Vb
    le(gamma, abs(np.trace(A)/8))
    H = (A + A.conj().T) / 2
    target = np.diag(np.where(z[:, 2] == 0, 1., cos(2*angle)))
    le(np.linalg.norm(H[:, code] - np.eye(8)[:, code] @ target) / 2, 2*delta)

    # Ignore the ancillary outcome when calculating the Bell distribution.
    K = (Ca.conj().T @ Cb @ J).reshape(8, 2, 8)
    eq(K[:, 0, :], A)
    mass = sum(abs(coeffs(K[:, j, :], basis))**2 for j in (0, 1))
    eq(mass.sum(), 1.)
    eq(mass[0], (1 + cos(pi/3-eps)) / 8)
    assert mass[0] > abs(np.trace(A)/8)**2
    IA = influence(A, basis, weights)
    le(influence(H, basis, weights), IA)
    assert IA < mass @ weights

    # Partial trace with erased wires grouped first, for every erasure.
    for t in range(4):
        losses, mistakes = [], []
        for erased in combinations(range(3), t):
            kept = tuple(j for j in range(3) if j not in erased)
            order = erased + kept
            a, b = 2**t, 2**(3-t)
            axes = order + tuple(i + 3 for i in order)
            grouped = H.reshape((2,)*6).transpose(axes).reshape(a, b, a, b)
            survivor = np.einsum("ijil->jl", grouped) / a
            losses.append(hs2(grouped.reshape(8, 8) - np.kron(np.eye(a), survivor)))
            states = []
            for vec in np.eye(8)[code]:
                mat = vec.reshape((2,)*3).transpose(order).reshape(a, b)
                states.append(mat.T @ mat.conj())
            states = np.array(states)
            val, vec = np.linalg.eigh(survivor)
            zero = vec[:, val >= cos(angle)**2]
            p_zero = np.einsum("xij,ji->x", states, zero @ zero.conj().T).real
            error = np.mean(np.where(z[:, 2] == 0, 1-p_zero, p_zero))
            mistakes.append(error)
            _, joint = pretty_good(states / len(states))
            dist = (z[:, None, :] != z[None, :, :]).sum(axis=-1)
            le((joint * dist).sum() / 2, 2 * error)
            listed = dist < 1
            assert np.all(listed.sum(axis=0) == 2)
            le(joint[listed].sum(), 2*b/4)
            if erased == (1, 2):
                eq(np.trace(joint), 1/2)
                eq(joint[listed].sum(), 1)
            if t == 3:
                eq(np.trace(joint), 1/4)
                eq(joint[listed].sum(), 1/2)
        le(np.mean(losses), t * IA / 3)
        le(np.mean(mistakes), (2*delta + sqrt(t*IA/(3*0.5)))**2 / sin(angle)**4)
    print("Spare width: ambient trace, comparison, joint return, all 8 erasures and lists")


def main():
    rng = np.random.default_rng(SEED)
    ex = hamming_example()
    check_influence(ex, rng)
    check_parity_tree()
    check_robust_gate_bound(ex)
    check_choi_and_depth(rng)
    check_discrimination()
    check_reference_selection()
    check_spare_circuits()
    print("PASS: all deterministic finite checks")


if __name__ == "__main__":
    main()
