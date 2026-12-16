# PC-90107 computational record

Case 8 of QuantumSavory/QuantumExpanders.jl at 71058f87fc91c0d1f16e8932769a990b3e5609ef. Selected factual steps on 16 December 2026 UTC. AI assistance included algorithm development, code, source comparison, calculations and writing. This log is curated and a native session export is separate.

## Input, X exclusion and connected Z search

* 15:27–15:40. Reconstructed both check spaces using the pinned generator and translation formulas. Verified the earlier upper bound 35 and exhausted every single-index slice. Each of the eight has minimum nonzero-tag weight 35. The earlier partial run gave X at least 40 and Z at least 25.
* From 15:47. Reworked the Z search to distinguish occupancy on each side. Developed a second traversal for connected supports of a possible minimum when both sides have at least nine active vertices. Verified the order-four action by the incidence relation and by row-space comparison. Computed a second logical membership test on the j=0 slice.
* At cutoff 30 the connected traversal used 107,940 seeds and 58,619,645 calls. Of the 40 qualifying terminal occurrences all had zero tag. A higher-cutoff exploration was unnecessary after the weight-31 detection. Only completed cutoff-30 runs enter the Z exclusion.
* 16:03–16:06. Rebuilt x_search.cpp and reran the X command from the proof package. Reproduced the archived result of 77,520 free sets and zero low-weight logicals. Independently verified the Z support from the source table with all 15 nonzero dual words, using least-significant-bit pivots.
* 16:07–16:08. Compared both full row spaces from this independent reconstruction against the actual search input. Rebuilt the connected-support search and reproduced all 40 rows of large30.txt. Repeated the positive control on orbit 298 and checked the degree schedule.

The pinned source SHA-256 hashes recorded and checked by source_audit.py are

    987fa879352a5872e96259d1a083a53cbcdc5d7bcba1ed7fd82a131edc1483be  test/test_lifted_quantum_tanner_table2.jl
    e42e10f6f3014cf020e95b53396a383199266ba568ba253ab40e77bf92cc744b  src/lifted_quantum_tanner.jl

## Small-side Z calculation

Times below are UTC.

* 2026-12-16 15:47–15:51. Examined the earlier weight-24 exclusion and its free-set solver. Tests on coarser group and coordinate projections did not supply the target lower bound. Enumerated symmetry actions, obtaining the simultaneous left and right rotations used here.
* 15:52–15:57. Developed four-free-block elimination, tie scheduling, a fixed-bit lower bound and the extra quotient by the image of the free kernel in a chosen block. The first generic cutoff-34 runs were too costly. In particular dense free kernels made direct traversal expensive. The block projection permitted a much tighter test.
* 15:58–16:05. Ran the two orientations in the two small-support regimes at cutoff 29. All four scans completed and the low-pivot rank audit matched. Continued to the remaining weights.
* 16:01–16:02. A cutoff-31 scan hit left orbit 298, mask 312320, free block weights 7, 6, 6 and 6, and exterior weight 6. Two degree-three exterior words were recovered by a syndrome lookup. The resulting support has weight 31, zero syndrome, nonzero tag and Z augmented rank 637. This replaces the initial target of proving 35. The accompanying positive control shows how to reproduce the hit with the cutoff-30 source and only the threshold raised.
* From 16:02 UTC. Final cutoff-30 exclusions used the four free blocks. Compiled with g++ -std=c++20 -O3 -march=native bound30.cpp -o b30. For each orientation (0 left, 1 right), mode 0 covered through seven occupied source vertices. Mode 1 covered eight. The original commands were ./b30 i n 2000 mode side < gen8.txt with i ranging from 0 through n-1. The worker count n was one for both mode-0 runs, three for mode 1 on the left, and two for mode 1 on the right. Several high-cost mode-1 masks were also dispatched individually with ./b30 index 1225 1225 1 side < gen8.txt. Both upper limits 2000 and 1225 include exactly the same 1225 masks. Complete output rows were merged by mask index, checking duplicate rows for identical deterministic fields, with only the elapsed time column removed. The replay script uses a uniform worker count and limit 1225.
* 16:10. All four transcripts passed the independent low-pivot rank and coverage audit. The four files contain 31,570,145,483 matching family occurrences, 7,804,659,112 passing the first weight bound and 514,762,789 recursive nodes passing branch bounds.
* 16:11–16:13. Checked the proposal, GitHub issue and PR index, and Physics Commons solutions listing. No second solution was identified there at that time. This search does not establish external priority.

## Reproduction environment

Python 3.12.16, GNU g++ 14.2.0, Linux. The single-case commands are in run.sh and small.sh. Only elapsed times are removed from the small-side transcripts.

* 16:07:58–16:15:06 UTC. A separate full replay of all four small-side searches used sh small.sh 8 and fresh compilation. It reproduced all 4,900 rows byte for byte after the specified removal of elapsed time. Elapsed time was 428.6 seconds on the shared research machine. The independent rank and mask audit passed again. The X and connected-support programs were replayed separately as recorded above.
