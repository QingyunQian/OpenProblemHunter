# Sources and scope for PC-008897

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Scope

The question asks for the unbounded-energy two-way LOCC capacity of a thermal attenuator. The result here is a partial solution. The main contribution is a certified rate table for regions of the physical parameter space. It combines a rectangular choice of syndrome domain for a hexagonal grid, separate distillation decisions for 576 bins, Bell-pair recurrence, and an integer proof of the resulting inequalities. In the hexagonal calculation, keeping the row modulo four resolves the dependence of the horizontal logical error on the vertical lattice shift.

## Public literature checks

* [Pirandola, Laurenza, Ottaviani and Banchi, Fundamental limits of repeaterless quantum communications](https://arxiv.org/abs/1510.08863) gives the PLOB upper bound. [Barber and Pirandola, PPT-assisted capacities of bosonic Gaussian channels](https://arxiv.org/abs/2610.26783) attains this with completely PPT-preserving assistance. The allowed operations in PC-008897 are LOCC.
* [Mele, Lami and Giovannetti](https://arxiv.org/abs/2303.12867) establish positivity throughout the non-entanglement-breaking range and give recurrence and hashing protocols. [Barber and Pirandola](https://arxiv.org/abs/2609.27792) improve two-way rates by qubit-bosonic distribution and distillation search. These precede the present bounds.
* [Barber and Pirandola, Beyond reverse coherent information in thermal-loss channels](https://arxiv.org/pdf/2612.37471) proves strict improvement over RCI throughout the open range in Theorem 2. Appendix B.8 provides a concrete guarantee at $(0.97,10)$. Our lower bound at that point exceeds their displayed $C+0.002$ guarantee by more than $0.0549$ qubits per use. This compares explicit guarantees, without claiming a global optimization of their protocols.
* [Pantaleoni, Baragiola and Menicucci](https://arxiv.org/abs/2210.09494) and [Shaw, Doherty and Grimsmo](https://arxiv.org/abs/2210.14919) develop Zak and stabilizer subsystem descriptions of GKP codes. [Subramanian, Zheng and Jiang](https://arxiv.org/abs/2505.10499) analyze analog error information in concatenated square grid codes. Related use of amplification and GKP postselection appears in [Fukui, Alexander and van Loock](https://arxiv.org/abs/2011.14876). Our proof includes the wave-packet limit to justify the finite classical register for both lattices.
* [Bennett, DiVincenzo, Smolin and Wootters](https://arxiv.org/abs/quant-ph/9604024) give the Bell-diagonal hashing protocol. [Adaptive entanglement purification](https://arxiv.org/abs/quant-ph/0702156) predates this work. The elementary recurrence used here is derived in the proof.

Searches covered thermal-loss two-way lower bounds, analog GKP syndromes with postselection, Gaussian displacement coding, adaptive recurrence and the cited numerical benchmark. No claim is made about the optimum over all earlier protocol families or all possible lattices.

## Reproducibility

Run `python3 verify.py` with Python 3.8 or newer. It uses integer operations and standard-library rational arithmetic. Only the initial Bell probabilities, recurrence, hashing and the indicated rational comparisons are computer checked. The implementation and coding argument are analytic.

The following output was obtained in a single-process run with all assertions enabled. The first field is $100s_0$, followed by the lattice and the two downward-rounded rate bounds.

```text
30 hex 0.339269139 0.360607671
33 hex 0.257584156 0.281913485
35 hex 0.209557579 0.235469786
37 hex 0.167325969 0.194244013
40 hex 0.113680081 0.141723958
50 square 0.014573310 0.051440312
60 square 0.000000000 0.013369387
75 square 0.000000000 0.001086787
90 square 0.000000000 0.000010773
```
