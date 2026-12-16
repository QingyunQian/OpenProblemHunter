# PC-90107 · Exact distance 31 for the [[1120,4]] lifted quantum Tanner code

**Result.** For [case 8 of the specified construction](https://github.com/OpenRSI-Foundation/physics-commons/issues/1188), $d=d_Z=31$ and $d_X\ge40$. This answers the minimum-distance question. The separate value of $d_X$ is not determined. The [problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90107) specifies ideal syndrome measurement and binary physical weight.

[Proof](PC-90107.pdf) · [Text](proof.md) · [Witness](witness.txt) · [Small-side proof](small.md) · [Connected-support proof](large.md) · [Research log](log.md) · [Development records](trace/README.md)

## Reproduction

Use a 64-bit Linux system with Python 3.10+, g++ with C++20 support, GNU coreutils and standard shell tools. Keep assertions enabled. The run uses no external Python packages and no network connection. The full run may take several minutes or longer, depending on processor and worker count. The X and connected-support steps each run on one core. Only the four small-side runs use the supplied number of workers (1 to 32, default 1).

    sh run.sh --quick
    sh run.sh 4

Quick mode checks the file hashes, regenerates the checks and tags, verifies the new logical support and the old control, enumerates the degree profiles, verifies the symmetry, audits the transcripts by independent elimination and reruns the positive control. **Only the full command repeats the three exhaustive exclusion programs.** It compares their outputs with the reference files and ends with

    PASS d_Z = d = 31 and d_X >= 40

A timeout, compilation error or failed comparison is inconclusive. The C++ searches abort if a counterexample is found. The positive control alone deliberately runs a child process with a raised cutoff, checks its expected detection and reconstructs the support from the masks.

## Inputs and independent comparison

Use [the source table](https://github.com/QuantumSavory/QuantumExpanders.jl/blob/71058f87fc91c0d1f16e8932769a990b3e5609ef/test/test_lifted_quantum_tanner_table2.jl#L275-L310) and [the constructor](https://github.com/QuantumSavory/QuantumExpanders.jl/blob/71058f87fc91c0d1f16e8932769a990b3e5609ef/src/lifted_quantum_tanner.jl#L40-L158) at QuantumSavory/QuantumExpanders.jl commit 71058f87fc91c0d1f16e8932769a990b3e5609ef, case 8. The one-based permutation is [1,2,3,6,4,7,5]. The qubit convention is given in Section 1 of the proof. The group elements are ordered lexicographically by images. If a Julia object uses a different ordering of the 20 group elements, transport each qubit by the corresponding within-block permutation before comparing the support.

The Python generator uses the pinned formulas. No native Julia execution was used. The optional source audit takes the original files as data. It checks their SHA-256 digests, reads the numeric constants, generates checks in a second implementation with redundant dual rows, verifies both full row spaces against gen8.txt, and confirms the weight-31 witness. The original files are needed only for this optional command, which was run in the research workspace.

    python3 -BIS source_audit.py /path/to/test_lifted_quantum_tanner_table2.jl /path/to/lifted_quantum_tanner.jl

Compare with [source_audit.txt](source_audit.txt). The historical weight-35 control in [instance.txt](instance.txt) and the eight single-index minima are auxiliary checks. The improved witness in [witness.txt](witness.txt) uses several different first indices.

## Reproduction files

- [instance.py](instance.py) builds the matrices, checks equivalent row and edge constructions, and generates [gen8.txt](gen8.txt). Each section begins with number of vertices per side, local syndrome bits, edges per vertex and tag bits. The first section is for X errors and the second for Z errors. Each qubit then gives two vertices, two syndrome masks and one tag.
- [confirm.py](confirm.py) checks the new support using the row formula and low-pivot elimination. [recover.py](recover.py) finds the two exterior triples given the four free masks. [positive.py](positive.py) raises the cutoff only on left orbit 298 and recovers the same support. It is a detection test only.
- [x_search.cpp](x_search.cpp) with arguments X and 0 repeats the seven-free-block X exclusion. Compare [X-left.txt](X-left.txt). Only the X mode is used here.
- [schedule30.py](schedule30.py) checks the weight profiles, order-four action, tag spaces and witness. [bound30.cpp](bound30.cpp) searches through weight 30 on both sides with at most eight occupied sources. [small.sh](small.sh) drives this search. [small.py](small.py) independently checks all 4,900 transcript rows, four-block kernels and every three-block kernel. See [small-audit.txt](small-audit.txt) for counters.
- [large_input.py](large_input.py) generates the graph file [dat](dat), checks an alternative tag and verifies the symmetry on every edge. [large.cpp](large.cpp) searches connected supports occupying at least nine vertices on each side. See [large30.txt](large30.txt).
- SHA256SUMS covers every other file in this directory. All reference outputs use integer counts. Times are omitted in the deterministic small-side files.

Prepared for Qingyun Qian, The Hong Kong University of Science and Technology (Guangzhou). OpenAI Codex assisted with the mathematics, implementation, execution, audits and writing. This is a computational proof for expert review.

The construction is due to [Mian et al.](https://arxiv.org/abs/2608.12509). Parts of the generator and elimination approach build on [prior case 5/6 code](https://github.com/QingyunQian/OpenProblemHunter/tree/76e0fe309a08119de7e3f858adec413ace664d7f/problems/PC-090105-PC-090106-lifted-distance). The attached NOTICE and Apache-2.0 license document the reused code.
