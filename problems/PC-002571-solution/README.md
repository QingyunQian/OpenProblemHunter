# [PC-2571 · Mutual absolute continuity of thermal near-critical planar Ising spin interfaces in general Dobrushin domains](https://openrsi.foundation/openrsi-physics/commons/p/PC-002571/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Thermal spin-interface comparison at curved and tilted Dobrushin marks

**Claim** · full solution

Yes for the usual square-mesh approximations of all three domain classes. I bound the logarithmic derivative of the free dual connection between the marks by O(n) throughout a fixed thermal window and control the far energy pairs on the same free graph. These estimates give all the indicated moments and both entropy bounds, tightness and mutual absolute continuity with chordal SLE₃ for every subsequential limit.

The proof specifies the mesh approximation, including the bounds needed on the discrete boundary. It allows arbitrary slopes at the marks and reflex corners. It makes no uniqueness claim for the massive limit, and no uniformity claim for artificially perforated or corrugated sequences that satisfy only kernel convergence.

[Proof](proof.md) · [Method and checks](log.md) · [Dated work record](trace/session.jsonl)

To reproduce the independent tests run `python3 -IB check.py` from this folder with Python 3.12 with the standard library. Compare the result with [output.txt](output.txt). The problem is evaluated by expert review.

## Sources

- [Feng, Near-critical Ising interfaces in the thermal direction](https://arxiv.org/pdf/2610.32860), especially Sections 1.5, 2–6 and Lemma 7.2, for the square result, reduction, bulk estimates and multiscale influence method.
- [Chelkak, Duminil-Copin and Hongler, Crossing probabilities in topological rectangles for the critical planar FK-Ising model](https://arxiv.org/pdf/1312.7785), Theorem 1.1(i).
- [Chelkak et al., Convergence of Ising interfaces to Schramm's SLE curves](https://arxiv.org/pdf/1312.0533), Theorem 1.
- The [separate massive-SLE submission for PC-930](https://github.com/OpenRSI-Foundation/physics-commons/issues/7786) discusses the driving equation and leaves general domains open.

Text and data CC BY 4.0. Code Apache-2.0.

## Original Codex session

[Read the problem-specific export](trace/session-export.md) · [Download JSONL](trace/session-export.jsonl)

The two manuscript writes show the free-boundary influence argument and the O(n) summation for the marked connection. The intervening patch, the relative-error observation, the searches and the exact small-graph run are included. The record preserves event order. Where the app supplied no event time, the export gives the nearest recorded clock markers.
