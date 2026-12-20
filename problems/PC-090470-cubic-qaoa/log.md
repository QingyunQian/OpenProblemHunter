# Work log for PC-90470

Qingyun Qian submitted [proposal #3694](https://github.com/OpenRSI-Foundation/physics-commons/issues/3694) at 13:07 UTC on 19 December 2026. The [development records](trace/README.md) cover the solution work from 13:23 to 15:06 UTC that day. See [RESEARCH.md](RESEARCH.md) for the technical chronology. The maintainer assigned PC-90470 at 05:56 UTC on 20 December. The proof was developed between proposal submission and acceptance.

On 20 December a clean invocation of `OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 bash verify.sh` on a remote Linux CPU ran from 08:24:45 to 08:26:04 UTC. [The output](check_output.txt) records zero unresolved angular regions, 73 subboxes using local concavity, agreement of all 123 counting checks and 347 statevector comparisons. The checker is supplied by the authors. The problem did not specify a project checker when accepted.

The literature comparison is with [Wurtz and Love](https://arxiv.org/pdf/2010.11209), [Wurtz and Lykov](https://arxiv.org/pdf/2107.00677), and [Binkowski](https://arxiv.org/pdf/2609.27703v2). The [complete bipartite analysis in §10.31.5](https://arxiv.org/pdf/2612.01141#page=119) concerns depth two. The present theorem fixes degree and depth at three.

Tools included OpenAI Codex, Python 3, C++17, GCC and OpenMP. All computation ran on remote CPUs. Text and data are released under CC BY 4.0 and original code under Apache-2.0.
