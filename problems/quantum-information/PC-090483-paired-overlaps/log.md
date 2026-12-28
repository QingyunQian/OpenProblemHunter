# Work log

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

28 December 2026 UTC. I used GPT-6 in Codex for the research, writing, coding and review in a single session. All program runs were on a remote CPU.

The starting point was [the earlier forest argument](https://github.com/QingyunQian/OpenProblemHunter/blob/d9c5745d5790a6334bdbebbc8191a032f0b5eaa4/problems/quantum-information/PC-090483-overlapping-checks/forest.md). Its single-overlap side observations follow separate tree branches. In the different-axis case a neighboring check can be observed by projecting a physical Pauli output onto a binary coordinate. Assigning disjoint sites for these observations avoids an independence assumption on branches of a graph with cycles.

The calculations used three stages. First I evaluated small channels and conditional sign information to choose the local tests. Next I bounded all large weights by the mixed one-bit comparison in [the proof](proof.md). Then I replaced the finite numerical comparisons by the integer inequalities in [check.py](check.py). The analytical estimates do not use the exploratory numerical values.

Two complete runs gave the same reported values. A separate high-precision comparison of selected entries of the upper log tables used 70 decimal digits. Its initial invocation could not import the local script in isolated Python mode. Loading the same file by path succeeded. This extra check is independent of the rational certificate and is not needed to use it.
