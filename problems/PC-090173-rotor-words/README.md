# PC-90173 · Periodic codes of three rotors at energy 11/2

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

**Partial result for review.** In [PC-90173](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90173), put a 1 at each event whose two neighbors have different labels and a 0 otherwise. Read through the joins for periodic words.

The [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/1913) excludes equal adjacent labels and 11111. I additionally exclude 111100, 001111 and 0011100. I realize every unequal-neighbor sequence with no 111 and the cycle of bits 1110, including its rotations. Together the tests decide every periodic label input of lengths 1 through 6 and 8. A full criterion for arbitrary periods remains open. The example 12123 is excluded, and 12132123 is realized.

The distinct finite blocks across trajectories number exactly **354 at length eight and 678 at length nine**. At length eight, only 210 of the ordered words can repeat periodically. These counts use labels before quotienting by symmetries.

## Reading guide

1. [Proof, graph of transitions and word counts](proof.md)
2. [Error bounds and interval tests](numerics.md)
3. [Replay output](checked.txt), [finite witnesses](seeds.txt) and [detailed outputs](trace)
4. [Research record and limitations](log.md)

## Reproduction

Tested with GCC 13.3 on x86-64 Linux and Python 3.12.3. The proof checks need the Python standard library and GCC with signed 128-bit integers and arithmetic right shift. From this directory run

~~~sh
python3 -B replay.py 5
~~~

The argument is the CPU worker count. The runner compiles into a temporary directory with nonrecovering undefined-behavior checks. It verifies constants, every transition strip, both shooting endpoints and the parameter interval between them, all finite seeds, two negative controls, the combinatorial consequences and all 127 exclusion strips. It compares the regenerated output to the archived files. Expect several minutes on five CPU workers. Require a zero exit status and the final PASS line.

For a quick audit of the arithmetic and combinatorics using the saved outputs, run

~~~sh
python3 -B constants.py
python3 -B words.py trace/finite.log
~~~

For a separate numerical check using NumPy 2.4.3 and SciPy 1.17.1 run `python3 -B cross.py` and compare [cross.txt](cross.txt). This diagnostic integrates all three rotor angles directly. Only the interval tests certify the hitting order.

## Sources and credit

* [Krishnaswami and Rameshan, November revision](https://arxiv.org/pdf/2606.25766v2), particularly Sections 6 and 7.
* [Original proposal #1913](https://github.com/OpenRSI-Foundation/physics-commons/issues/1913) and its [pinned supporting material](https://github.com/DelicateNorman/pc-open-questions-20261216/tree/2fe614c1f0059af36caa598201d97cc07961708c/rotor). I rely on the no-repeat result and use their coordinates, energy metric and projected Hessian estimates. The new verifier encloses the two-coordinate flow with interval Taylor coefficients. External materials remain subject to their own terms.

OpenAI Codex assisted with the search, proof, code, checks and writing. Original text and data in this folder are licensed under CC BY 4.0 and original code under Apache-2.0.
