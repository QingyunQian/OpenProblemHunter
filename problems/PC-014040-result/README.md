# PC-14040 · A bounded autonomous clock produces two good branchings with a complete overlap graph

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can complexity-defined wavefunction branches violate the forward tree structure?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14040)

**Full solution**. Explicit counterexample for the Taylor–McCulloch gate criterion. The unitary is a time-independent finite-range Hamiltonian on a fixed-width strip. The two decompositions each have two branches of equal weight.

At two times proportional to system size both gaps are linear. Every later branch has overlap modulus exactly one half with each forward-evolved earlier branch, and the early record persists for a time interval of linear length.

The engineered example concerns a universal forward-tree inference from the stated pairwise criterion. It gives no frequency estimate for generic Hamiltonians and no conclusion for Weingarten's minimization.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
