# Work log for PC-90155

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

28 December 2026 UTC. I used GPT-6 in Codex for the research, proof, finite tests and writing. This round used one session without delegated work. All program runs were on a remote CPU.

The starting point was the two-heavy-site case in [#12175](https://github.com/OpenRSI-Foundation/physics-commons/issues/12175). The original path argument did not allow heavy extras and deleted a different set of rows. Here the first deletion uses heavy leaves only, and the second includes all leaves. The graph of just the E rows before this second deletion supplies a component bound that survives the loss of shortcuts. The case where a disappearing K row could act as a shortcut is handled separately in §2 of [windows.md](windows.md).

The new estimate in [cliques.md](cliques.md) retains only the X labels occurring along a shortest path until the last step. Commutation is still exact after this projection. For the return to all labels I checked both ways a third label on a pair of extras can use the four available slots. The independent finite calculation enumerates its possible occurrences and all initial bits of the recurrence.

The simplex example has 20 sites, with X and Z ranks ten each in the full example. It permits both deletions to be tested on smaller check lists. The periodic strips have positive dimension and arbitrarily long alternating intervals. These are tests of specific features of the argument. There is no official checking program.
