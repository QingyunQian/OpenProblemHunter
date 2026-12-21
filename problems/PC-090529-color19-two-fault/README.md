# A 71-CNOT witness for the 19-qubit color code

For [PC-90529](https://github.com/OpenRSI-Foundation/physics-commons/issues/3752), **the 19-qubit minimum is at most 71**. The objective is raw CNOT count with arbitrary finite workspace, fixed gates, postselection and the two separate residual tests. The supplied [JSON circuit](circuit.json) uses 19 data wires and 9 auxiliary wires, all initialized once. All nine measurements must report zero. This trades more simultaneous wires for one fewer CNOT than the 72-gate upper bound. The minimum and the 17-qubit part are open.

## Origin and modification

We started with christopherhamilton_r's [QArena color19-t2 submission #243](https://qarena.ai/b/ftprep/leaderboard?i=color19-t2) as represented by REC_COLOR19_72CX in the [pinned proposal verifier](https://github.com/QingyunQian/OpenProblemHunter/blob/647f6f7c78fbe9cbbbd0ade3d1d87a93cfe3ec96/proposals/minimum-cnot-count-fault-tolerant-color-code-zero-preparation/verify.py). The source circuit is credited there under CC BY 4.0. Our JSON is a modified version under the same license. The QArena acceptance-adjusted cost is a different objective.

Unroll each auxiliary lifetime to a fresh wire in preparation order starting at 19. In these **pre-compaction** indices the two interactions from flag 26 to check 25 are removed. Use one interaction from X-check wire 23 to 25 and reorder the verification and late encoding operations. In particular, 23 also interacts with 24. This changes error signatures. Simply deleting one original CNOT did not pass the reference test. Renumber the nine surviving auxiliaries densely and move preparations to the start and measurements to the end on disjoint wires.

## Verification

Use Python 3.10 or later with assertions enabled. Save the linked proposal checker as cal529.py in this directory.

```
python3 cal529.py --code color19 --check-json circuit.json
python3 independent.py
```

The first reports CANDIDATE ACCEPTED with 71 CNOTs, 108 locations, 9 measurements and 8,403 grouped pair pattern checks.

The second is a separate standard-library checker restricted to this witness format. On the noiseless branch the computational support is a uniform binary linear space. Forward multiplication maps the plus generators onto exactly the direct sum of the X-check space on the data and the independent measured-plus axes on auxiliaries. All phases are positive. This proves factorization, logical zero and certain acceptance.

It propagates every allowed Pauli alternative through the remaining CNOTs and records every flipped measurement bit. A single fault is accepted for a zero flip mask. Two faults are accepted when their masks coincide. For each accepted event it tests X membership in the union of translates of the check row space by all errors of weight at most the fault count. For Z it tests membership of the syndrome in the image of the same weight ball, implementing the quotient by the kernel. Every alternative is counted with its multiplicity.

|Fault count|All alternatives|Accepted|Violations|
|---|---:|---:|---:|
|1|1,102|184|0|
|2 on distinct operations|599,196|29,327|0|

These counts include preparations and reported-bit flips. No independence or noise-rate approximation enters the test.

## Optional search replay

```
python3 export_seed.py
g++ -O3 search.cpp -o search
./search <529.in
```

The seed export uses the same cal529.py. The heuristic scores X and Z masks backward, then anneals swaps and insertions. The search is for candidates only. On GCC 13.3.0 with libstdc++ and seed 251 it returned zero at restart 328, iteration 3528. File 529best lists control/target pairs before compaction. Drop unused index 26, decrease indices above 26 by one, and retain the reset and measurement bases in the JSON. Random distribution implementations can differ across platforms. The two checkers above are deterministic and do not depend on rerunning search.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. External sources retain their respective terms. The trajectory records selected commands and results in UTC with third-party excerpts and unrelated material omitted.
