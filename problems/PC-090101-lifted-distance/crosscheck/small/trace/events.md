# Small-support computation record

Times are approximate, on 2026-12-16 UTC. The four final jobs used one OpenMP thread apiece. Machine-dependent elapsed times serve only as diagnostics. The transcript digests exclude them.

* 17:51–17:53. Reused the case 7 data and checked the other orientation by swapping endpoints and labels. [leftaudit.log](leftaudit.log) records the first kernel-dimension check on the 3,060 left masks per sector. The distributed audit independently checks both orientations using representatives of the verified threefold action.
* 17:53–17:57. The initial right-source jobs became slow on coinciding residuals. [initial.txt](initial.txt) and [initial.log](initial.log) contain the first three result rows and the first two timing samples from the pilot. Both jobs were stopped early. Their results play no role in the exclusion.
* 17:56–17:59. Added three necessary tag-difference tests to the pair filter. A separate pilot took 3.18 seconds through the first ten right X systems, compared with 28.24 seconds in the initial pilot. See [tag-gate.log](tag-gate.log). Then generated a smaller placement schedule. [cover.log](cover.log) lists the heavy-set size, marked count, target count, candidate count and selected count in each greedy pass. The audit checks the resulting coverage directly.
* 17:59. Rebuilt the program and started the exhaustive runs from index zero with this schedule. Three jobs began at about 17:59:20 and left Z followed around 17:59:55. [RX.log](RX.log), [RZ.log](RZ.log), [LX.log](LX.log) and [LZ.log](LZ.log) give sector, completed systems and elapsed search seconds at intervals of ten systems. The original scheduler and solver were built with g++ 14.2.0 using `-std=c++20 -march=native -O3` and additionally `-fopenmp` for the solver. The distributed solver has one explanatory comment corrected. The schedule generator has braces around a one-statement print loop.
* 18:05–18:06. The first final job finished, followed by the [quick audit](quick.txt). A fresh build of the distributed solver reproduced rows 31 and 32 (zero-based indices) in all four jobs byte for byte. [spotcheck.txt](spotcheck.txt) records SHA-256 of the two-row files. The commands below reproduce these samples from the distributed `small` directory. This sample comparison is separate from the complete original search.

```sh
g++ -std=c++20 -march=native -O3 cover.cpp -o cover
./cover >cover.txt
g++ -std=c++20 -march=native -O3 -fopenmp small.cpp -o small-bin
for sector in X Z
do
    OMP_NUM_THREADS=1 ./small-bin ../dat "$sector" 31 33 >"repeatR$sector"
    OMP_NUM_THREADS=1 ./small-bin ../left.dat "$sector" 31 33 >"repeatL$sector"
done
sha256sum -c trace/spotcheck.txt
```

* 18:07. All four jobs completed. The [record audit](audit.txt) checked all 4,080 systems and compared all four canonical transcript hashes using `small.py --replay`. Each sector and orientation had 11,913,345,024 probes. The largest elapsed time reported by a single job was 467.245 seconds.
* 18:07–18:08. A separate positive-control pilot with altered tags was stopped after a high-nullity example generated many matches. The distributed controls use smaller nullities to keep this test short. [control.txt](control.txt) and [control.log](control.log) record results from the artificial inputs only. They are excluded from the real totals.
