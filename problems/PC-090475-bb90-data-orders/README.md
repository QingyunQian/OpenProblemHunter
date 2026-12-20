# PC-90475 · BB90 and the necessity of aperiodic data orders

[Proof](proof.md) · [Proposal #3708](https://github.com/OpenRSI-Foundation/physics-commons/issues/3708) · [Research record](log.md) · [Verification output](verification.txt)

**Status.** Partial result for the six-cycle, one-ancilla problem. At distance ten the array of incident check orders on the data wires would have to break every nontrivial translation of the code. A fully aperiodic schedule is still unresolved.

## Reproduction on a CPU server

The commands below assume a fresh working directory containing this package, Python 3.12 with assertions enabled, GNU coreutils, g++ with C++17, and CaDiCaL 2.1.2 on PATH or named by the CADICAL environment variable. The Python code needs only the standard library. Allow about 1.5 GiB for regenerated text certificates. All output goes in the current package directory.

~~~sh
bash run.sh
~~~

The solver should return exit 20 for each of the five cases. The C++ checker separately derives the empty clause in each case. The proof logs can be regenerated from source and need not be distributed with the package. Different solver builds may produce different valid proofs. The checker supports positive-hint LRAT derivations as produced by the tested release. It does not trust SAT solver status or perform RAT steps.

* [code90.py](code90.py) can regenerate [words](words) by running it separately in a scratch copy. The file is already included. [audit.py](audit.py) checks the witnesses and the local integer certificate without running the search.
* [crosscheck.py](crosscheck.py) tests the local encoding on X and Z representatives and both data blocks. [replay.py](replay.py) uses [uni.py](uni.py) for the direct uniform schedule control.
* [encoding.py](encoding.py) defines a relaxation. [generate.py](generate.py) folds it by the indicated translations. [check.cpp](check.cpp) checks a certificate against the resulting DIMACS formula.
* To investigate the remaining case separately, running python3 -B generate.py 0 generates case0.cnf with no periodicity imposed. The five verified files do not include case0. A satisfying assignment to any relaxation would still require an actual schedule and distance certification.
* The negative control in the verification log uses a certificate with its last line removed. It must fail.

## Context

The original model is due to [Bravyi et al.](https://doi.org/10.1038/s41586-024-07107-7). See the [benchmark specification](https://qarena.ai/b/bbdcirc), the [paper linked for uniform schedules](https://arxiv.org/abs/2611.08247) and the [ordered-coloring reference](https://arxiv.org/abs/2609.40319). No third-party search or solver source is included. OpenAI Codex assisted with the derivation, implementation, experiments and writing. The research record is a selected activity log.

[Contributors](proof.md) · [Selected reproduction events](trace/events.jsonl)

Original text and data are licensed under CC BY 4.0. Original code is licensed under Apache-2.0.
