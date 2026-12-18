# Research record · PC-9836

2026-12-18, UTC. Selected timed events are included in trace/events.jsonl.

- 11:32–11:34. Read the reviewed addition, checked ID and topic matches, and compared filtered randomized benchmarking, raw linear XEB and work on modifying the estimator to control finite-depth mixing.
- 11:34–11:36. Targeted the ordinary ratio of depth-averaged signals after division by the ideal average at each depth. Keep the first copy traceless but allow the second copy to include the identity so nonunital errors are covered. The ideal gap permits control of the decay pole. Comparing residuals before and after noise cancels the entire zeroth-order transient.
- 11:36. To test whether the remaining second-order error is necessary, use lazy one-qubit Clifford gates and a Pauli diagonal change of basis that fixes preparation and readout. The lazy mass lets the gap vary independently of the conditional noise. Check positivity, physical errors and the raw curve using exact arithmetic.
- 11:36–11:37. Exact remote checks passed at gaps 1, 1/4, 1/17 and two noise strengths. Checked the single identity label by merging idle and active identity draws conditionally.
- 11:37–11:40. Derived the explicit two-circle perturbation bound, the short-depth example, the matching budget dependence and the sampling prescription. Checked that the mean physical infidelity is evaluated on the whole implemented step. The upper statement is conditional and the lower bound is worst-case.
