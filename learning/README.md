# Learning route

This project asks how much locality can survive when a feasible subspace is compressed to its information-theoretic minimum width or given a few extra qubits. Its central result combines code distance, Pauli influence and circuit resources.

The educational anchor is Ashley Montanaro and Tobias J. Osborne, [*Quantum boolean functions*, arXiv:0810.2435v5 (24 August 2010)](https://arxiv.org/abs/0810.2435v5), Chicago Journal of Theoretical Computer Science, 2010(1). It is especially useful for the Pauli-Fourier expansion, influence, and the operator-state correspondence.

- The [source-to-project bridge](MONTANARO_OSBORNE_BRIDGE.md) translates the notation and works through two examples. A Hamming code illustrates influence. A spare qubit illustrates how a trace can vanish and why comparing rotations helps.
- The [30 milestones](MILESTONES.md) link binary constraints, Fourier analysis and native circuit costs. The last three develop the erasure and relative-bit arguments.
- The [scientific account](../science/README.md) contains the definitions, complete proofs and limitations.

The map has 12 background milestones and 18 milestones on the scientific argument. The [spare-qubit theorem](../science/spare_circuits.md) also proves the state discrimination estimate needed for the last two milestones.
