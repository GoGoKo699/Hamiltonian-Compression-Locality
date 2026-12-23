# Reproducible finite checks

These deterministic tests check explicit small examples and algebraic identities
used in the scientific account. They do **not** establish the general
representation-independent results; those require the analytical proofs.

## Run

From this directory, using Python 3.10 or later:

```bash
python -m pip install -r requirements.txt
python verify.py
```

The script uses only NumPy and the Python standard library. No network, quantum
hardware, numerical optimization, credentials, external data or postselection
are needed at runtime. The default random generator seed is 20261218. The
numerical tolerance for the matrix checks is 2e-10 with relative tolerance
1e-10. The successful last line is `PASS: all deterministic finite checks`.

## What is checked

- **Hamming code:** exhaustive enumeration of the binary [7,4,3] code; rank
  verified by the sixteen distinct generator outputs; minimum pairwise
  distance three; generator field weights 1, 1, 2, 1, 2, 2, 3. Their sum
  attains the exact influence bound 12. Also checks one explicit
  penalty-manifold ordering and the support incidence under one-qubit erasure.
- **Arbitrary-basis identities:** the generator encoding and five seeded
  (complex) Haar-random four-qubit changes of basis. The script compares
  normalized Pauli influence, the direct sum of squared commutators, and the
  independently evaluated codeword-distance matrix formula. It checks the
  single-qubit Bloch-vector inequality and the aggregate lower bound.
- **Approximate degree:** Pauli expansions are orthogonally truncated at
  every possible degree; their normalized Hilbert–Schmidt errors and the
  robust degree inequality are checked.
- **Exact parity circuit:** the balanced compute–rotate–uncompute tree is
  simulated for all 57 nonempty supports in registers of one through five
  qubits. The matrices, inverse uncomputation, two-qubit gate counts and
  two-qubit layer depths are checked. An exact X-probe conjugation also checks
  the full-support Pauli component for this parity rotation.
- **Approximate native gate count:** for each Hamming coordinate, a small
  explicit one-qubit perturbation of the exact rotation supplies a measured
  Hilbert–Schmidt error. The identity mass, weighted-norm triangle bound,
  individual and averaged gate inequalities, and the depth envelope are
  checked. The exact upper construction uses ten CNOTs across the seven
  separate field rotations, compared with the analytical general lower
  bound of five two-qubit gates.
- **Choi and depth checks:** sixteen seeded five-qubit circuits with
  disjoint-pair layers at depths zero through three. Direct normalized Choi
  vectors verify the trace overlap, Hilbert–Schmidt distance, Bell-cell
  probabilities, Pauli influence, and disconnected-component product rule.
  Augmented backward causal cones are explicitly constructed and greedily
  colored; the tests compare the actual joint zero-Bell-test probabilities
  with the products in independent color classes and verify the resulting
  depth bound.
- **Spare encoded width.** The [comparison argument](../science/spare_circuits.md)
  has three finite tests. First, a four-word ensemble with noncommuting
  reduced states gives success 0.4776709006 for the pretty-good measurement.
  The test compares every binary grouping with direct binary effects and
  the optimal two-state success, for both full and singular average states.
  Second, a repeated-bit code of distance four has distinct gate-count and
  depth orderings. The selection procedure keeps two references inside
  each inexpensive subset and checks all candidate lists.
  Third, the even-parity example has exact encoded action and zero ambient
  trace. A separate four-word example includes an ancillary rotation by
  0.01 on the code and a much larger one outside. The test checks the
  comparison, the unconditional Bell distribution, the erasure loss,
  threshold decisions and list bounds across all eight erasure patterns.
  In particular, a surviving parity gives word success one half and
  relative-bit success one.

The exhaustive code enumeration and the parity-tree support enumeration are
finite exact-structure checks; the complex matrix computations are
floating-point checks. Random basis and random circuit samples are
illustrations, not a search over all possible encodings or circuits.
