# PC-7229 · Calibrating regional charges without exterior defects

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-007229/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [AI session record](trace/session_trajectory_redacted.jsonl) · [Revision log](log.md)

I add an input calibration test. The regional charge effects must agree in every background with a fixed quiet function of sharp internal defect records. The threaded toric relabelling fails on both winding-one words. For translation-invariant Pauli codes use the local check projectors and for abelian anyons use contractible packet charges. The existing obstruction in the nontrivial Lin–Levin model already applies without this additional test.

The local check or packet resolution is fixed before comparing spectators. The new proof includes joint-instrument transport and the distinction between coherent charge readout and a diagnostic refinement.

Run `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -B verify.py` using Python 3.10 or later, standard library only. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

* [Algebraic theory of abelian fractons and beyond](https://arxiv.org/abs/2610.40596), Section 9, poses the question and specifies the two fusion outcomes.
* [Lin and Levin, Loop braiding statistics in exactly soluble 3D lattice models](https://arxiv.org/abs/1503.00142), especially Sections II–IV and Appendix B, give the charge and membrane operations and explain the freedom in linked species labels.
* [Bachmann, Michalakis, Nachtergaele and Sims, Automorphic equivalence within gapped phases of quantum lattice systems](https://arxiv.org/abs/1102.0842) gives the quasi-local transport used for gapped paths.
* [Bullivant and Delcamp, Tube algebras, excitations statistics and compactification in gauge models of topological phases](https://arxiv.org/abs/1905.08673) was consulted as background. No classification by a particular gauge theory is assumed.

Text and data CC BY 4.0. Code Apache-2.0.
