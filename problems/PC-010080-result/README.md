# PC-10080 · Selecting density or velocity at the end of a nonvacuum quantum Euler cascade

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Which hydrodynamic component grows in a nonvacuum quantum Euler cascade?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10080)

**Full solution**. Component inflation relative to the full initial norm for both Madelung formulations. I distinguish an endpoint bound from a bound throughout the transfer.

Either component alone can exceed any prescribed factor at the final time while the other is bounded by twice the full initial norm. Both can also grow at the same endpoint. For near-plane-wave cascades of Giuliani and Scandone with fixed parameters, both become large together somewhere in a short interval ending at the growth time, so neither stays uniformly small along those transfers.

There is no claim about the exact split at a preassigned terminal instant of someone else's solution. The construction is qualitative and does not retain a polynomial transfer time bound. The uniform-in-time obstruction below is for the small Wiener neighborhood, not for arbitrary large phase gradients.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
