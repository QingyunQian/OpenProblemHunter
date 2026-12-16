# Work log for PC-90101

Qingyun Qian. Times use UTC. The program development was assisted by OpenAI Codex.

- 2026-12-16, previous work. A four-free-block search through 32 and evenness narrowed the possible values to 34, 36 and 38. Its near-threshold diagnostics found both weight-38 supports used here. These diagnostics gave upper bounds only.
- 17:26–17:29. Read the proposal and checked for solutions. Compared the earlier four-block search with a five-block alternative. An exploratory low-pivot calculation showed one orbit with a possible nonzero kernel tag per sector. I retained those families and did not assume that the free kernel consists of stabilizers.
- 17:30–17:34. Developed the exterior schedule through 36, including the ordered seven-word split. Compiled the [initial solver](trace/initial.cpp) using GNU C++20 and OpenMP. The first few hundred systems were slow because many different low-weight local words have identical projected syndromes.
- 17:34–17:42. Timed sections of the search. A simple partition by fingerprint still scanned long chains of equal-tag matches. Grouping the lists by both fingerprint and tag permitted the early skip only on free sets with identically zero kernel tag. Compared five systems in each sector to the first program on two machines. Stopped the incomplete first runs and restarted from system zero with the revised solver.
- 17:42–17:46. Completed both searches, 2,856 systems each. The new lower bound follows from the full runs, with no extrapolation from the earlier version. See [X](trace/X36.log) and [Z](trace/Z36.log). Read the newly posted [earlier interval](https://github.com/OpenRSI-Foundation/physics-commons/issues/1743) before preparing this extension.
- 17:46–17:53. Rebuilt the input, checked the frozen Julia parameters, audited the two witnesses and the free-set records. Repeated both primary searches on the opposite machines with library assertions. Both transcripts matched exactly. At cutoff 38, the X control found a different support and the Z control found a translation of the archived support. Both augmented ranks were 429. A separate 432-row elimination reproduced all per-stage family counts in both sectors.

## Representative commands

```sh
python3 -IS audit.py graph7.txt
g++ -std=c++20 -O3 -march=native -Wall -Wextra -fopenmp tag.cpp -o exhaust
OMP_NUM_THREADS=12 ./exhaust graph7.txt X >X.out 2>X.log
OMP_NUM_THREADS=12 ./exhaust graph7.txt Z >Z.out 2>Z.log
cmp X.out X36.txt
cmp Z.out Z36.txt
python3 -IS verify.py --mode positive
python3 -IS alternate.py build alt.cpp
g++ -std=c++20 -O3 -march=native -Wall -Wextra -fopenmp alt.cpp -o alt
OMP_NUM_THREADS=6 ./alt graph7.txt X >X.alt
python3 -IS alternate.py compare X36.txt X.alt
OMP_NUM_THREADS=6 ./alt graph7.txt Z >Z.alt
python3 -IS alternate.py compare Z36.txt Z.alt
```

The [driver](verify.py) automates these checks. [Selected redacted activity](trace/events.md) documents the search development. The original submissions and this extension use the same physical matrices.
