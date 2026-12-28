# A local obstruction to positive depolarizing hashing gain

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Partial answer to [PC-90483](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90483). In an independent stabilizer basis, consider a check of weight $w$ no heavier than any of its neighbors. On the union of its support and the neighbors' supports, require at most two checks per site with different nonidentity Pauli factors wherever two meet. Deleting the check strictly **increases** hashing gain by at least $10^{-3}\beta^w$ nats for all depolarizing probabilities $0\le p\le p_b\simeq0.1838417503$, where $\beta=(1-4p_b/3)^2$.

This rules out such a neighborhood in any minimum-rank positive witness. If the site condition holds throughout, it proves a converse at arbitrary rank and with arbitrary cycles. The setting is complementary to the single-site intersections in the [forest bound](https://github.com/QingyunQian/OpenProblemHunter/blob/d9c5745d5790a6334bdbebbc8191a032f0b5eaa4/problems/quantum-information/PC-090483-overlapping-checks/forest.md). A single check gives positive gain above $p_b$ in the positive-hashing range, so the boundary for positive finite gains within the present class is exact. The unrestricted transition remains undetermined.

## Reading and checking

* [Proof](proof.md) gives the conditional entropy test, the large-weight bound and the implications for families of codes.
* [Finite inequalities](finite.md) specifies the 283 comparisons and the numerical certificate for the base case of the large-weight estimate.
* Run `python3 -IB -Werror check.py` in this directory using Python 3.10 or later. The [certificate program](check.py) uses only the standard library and must run with assertions. Compare [checked.txt](checked.txt). Its calculations use integer and rational arithmetic. It verifies the finite inequalities used in the analytical proof. No official checker is supplied for the original question.
* [Work log](log.md) and [dated records](trace/README.md) describe the checks and scope.
