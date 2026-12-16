# PC-843 · Checking solver-supplied automata for square-lattice walks

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-843) · [Statement and benchmark constants in #97](https://github.com/OpenRSI-Foundation/physics-commons/issues/97) · [Verifier review](https://github.com/OpenRSI-Foundation/physics-commons/issues/1536)

## Scope and first run

A solver supplies a labelled automaton, proofs that its transitions cover walks, and a positive rational vector. The checker verifies the whole certificate with integer and rational arithmetic. A successful check proves $\mu\le r$ for ordinary square-lattice self-avoiding walks starting at the origin. The optional claim flags enforce $r<53/20$ or $r<105432502045487/39656386815908$, the exact upper benchmark in #97. The latter is slightly smaller than the rounded $2.6586513$.

The included examples test the checker. The strongest included bound is $2691/1000$, above both thresholds. No record or resolution is claimed. This checker addresses upper bounds only. Failure to verify a proposed certificate leaves the mathematical question open.

Use Python 3.12 and its standard library from this directory. The first command checks a four-state example. The other commands replay all test cases and compare the archived output and file checksums.

```sh
python3 -I verify.py --cover reset.jsonl
python3 -I replay.py > replay.log
diff -u check_output.txt replay.log
sha256sum -c SHA256SUMS
```

## General input format

Use `python3 -I verify.py --cover FILE.jsonl`. The file is UTF-8, one JSON object per line. Include one header followed by exactly $N$ rows numbered from zero in file order. The full example [reset.jsonl](reset.jsonl) merges length-three walk prefixes by square symmetries and resets at each block boundary.

```json
{"format":"saw-cover-v1","states":4,"upper":[10,3],"strict":false,"improve":false}
```

- `states` is a positive integer $N$. `upper` is $r=p/q$ with $1<r\le4$. Each rational pair in the input has two positive integer components. Each component may also be a lowercase hexadecimal string matching `0x[0-9a-f]+`, useful for large exact potentials.
- `strict` requires the target inequality when true. `improve` requires the benchmark inequality when true. Both fields are required booleans. All row checks run regardless of which claim is requested on a passing input. The output reports the actual comparisons for the submitted $r$.
- Every object requires exactly the keys shown for its type. Duplicate fields, floats, nonfinite numbers and booleans as integers fail.

Each row has this form, illustrated by the second state of the reset example.

```json
{"seen":[[-1,0]],"weight":[5,6],"step":[[2,0],[3,0],null,[3,4]]}
```

`seen` is a finite set $S_i$ of distinct previously visited sites in the current frame, encoded as a list of integer pairs excluding $(0,0)$. The endpoint is the origin of this frame. The initial state 0 must have empty `seen`. Multiple states may carry the same set, allowing arbitrary extra finite control. `weight` is a positive rational $v_i$. `step` has exactly four entries in E, N, W, S order, corresponding to $d=(1,0),(0,1),(-1,0),(0,-1)$. Put $B_i=S_i\cup\{(0,0)\}$.

1. Use `null` exactly when $d\in S_i$.
2. A free direction can have entry `[j,t]` with an in-range state index and $0\le t<8$. The map $R_t$ first reflects the second coordinate if $t\ge4$, then rotates counterclockwise by $t\bmod4$ quarter turns. Every successor mark $z\in S_j$ must satisfy $d+R_t^{-1}z\in B_i$. This permits forgetting arbitrary marks and changing the coordinate frame. The checker verifies each preimage.
3. A free direction can instead have `{"trap":[[x,y],...]}`, with distinct nonzero integer sites in the **old** frame. The listed set $C$ must contain $d$, be disjoint from $B_i$, and have every nearest neighbor of every member in $C\cup B_i$. The checker verifies all these requirements. There is no connectivity assumption.

For every state, even one unreachable from 0, the checker adds the successor weights once per retained direction and requires the sum to be at most $r v_i$. The submitted graph, marks, weights, frames and pockets are data. No solver code or unverified transition counts are loaded. A passing run exits 0 with `valid=true`, the submitted bound, exact maximum row ratio and graph statistics. Large rational components may print in hexadecimal. A failed check exits 1 with a reason. Treat interrupted or incomplete runs as inconclusive.

## Proof of coverage and growth bound

Maintain a frame at the current endpoint, starting with the identity. By induction the actual past contains every mark in $S_i$. A true walk cannot step on a mark. For a retained step the new coordinates of an old site $x$ are $R_t(x-d)$. Every checked successor mark therefore belongs to the actual past, including the old endpoint when needed.

Let $T$ be the largest pocket size, or zero if none is used. After entering a pocket on step $k$, a self-avoiding walk cannot leave it because every exit leads to a visited site. Its $n-k+1$ sites from that step through the end are distinct. Hence $n-k+1\le T$, which is impossible if $k\le n-T$. Every $n$-step walk with $n\ge T$ therefore has a retained prefix of length $n-T$.

The retained sequence of direction labels reconstructs the actual prefix, since each label determines the successor state and frame update from the current state. In particular rotations and reflections count with their original multiplicities. Write $M_{ij}$ for the number of retained labels from $i$ to $j$, and $m=\min_i v_i>0$. There are at most $4^T$ choices for the tail of each prefix. Nonnegativity, $\mathbf 1\le v/m$ and $Mv\le rv$ give

$$
c_n\le 4^T(M^{n-T}\mathbf 1)_0
\le 4^T r^{n-T}v_0/m.
$$

Taking $n$th roots and passing to the limit proves $\mu\le r$. This argument uses ordinary walks directly.

## Why the certificate class can reach a strict threshold

For every rational $\mu<r\le4$, a finite certificate exists in the abstract format. Indeed $c_n^{1/n}\to\mu$, so choose $L$ with $c_L<r^L$. Use a state for each ordinary self-avoiding prefix of length below $L$, including the empty root. Mark all prior sites relative to the endpoint. Extend each free direction with the identity frame, resetting to the empty root on step $L$. Resetting forgets marks and is always valid. No pocket is needed.

Fix $v_0=1$. Work backwards through nonroot levels, assigning $v_i=(\sum_{i\to j} v_j+\epsilon)/r$ with label multiplicities and a common rational $\epsilon>0$. All nonroot weights are then positive, including at dead ends. At $\epsilon=0$ the root's outgoing sum equals $c_L/r^{L-1}<r$ by expansion down the trie. That sum depends continuously on $\epsilon$, so a sufficiently small positive rational preserves its inequality. All weights are rational.

Consequently, if $\mu$ is strictly below either threshold, choose a rational $r$ strictly in between. The format admits a witness. This is an existence argument. The trie can be exponentially large, and the argument gives no practical size guarantee at either threshold or certificate at equality.

## Resource requirements

The `--cover` backend has no stencil, state-round, site-count, state-count or 8 MB policy limit. It snapshots the input rows in temporary storage and builds an eight-byte offset per row, with a 1,024-row in-memory cache. Temporary space is roughly the size of the rows plus $8N$ bytes. Cached rows, a single line, exact arithmetic and the input must fit the available resources. Filesystem and seek limits, unsigned 64-bit offset storage and Python's numeric parsing limits for decimal integers still apply. Slow random I/O and large denominators can dominate runtime. Use external resource limits when checking untrusted certificates.

The original generated-stencil mode remains available as `python3 -I verify.py FILE.json`. Its separate proof and complete input restrictions appear at the top of [verify.py](verify.py). Those include an 8,000,000-byte file limit, 96 stencil sites, 450,000 states, 250 powering rounds and $N(\text{rounds}+1)\le25,000,000$. It supports the target flag. The new benchmark flag belongs to `--cover`.

## Reproducibility

[replay.py](replay.py) runs every case in [check_output.txt](check_output.txt), checks exit codes and expected results, and creates temporary files automatically. The log specifies which cases also run under optimized Python. For the scale case, allow about 65 MB of temporary storage for the input and verification files together. The legacy radius-six graph is built in memory.

| Fixture or source | What the run checks |
| --- | --- |
| [reset.jsonl](reset.jsonl) | Four states, 13 retained labels, rational weights and a block reset. The exact maximum row ratio is $10/3$. |
| [history.jsonl](history.jsonl) | [make_cover.py](make_cover.py) with `history 7` regenerates this file byte-for-byte. It stores ordered seven-step histories up to square symmetries, with 427 states, 1,174 labels and three checked singleton pockets. Its search heuristic considers pockets up to eight sites and iterates $v\gets\mathbf1+Mv$ 30 times. These choices affect the generator only. |
| `make_cover.py scale 450001` | A streaming stress fixture with 450,001 reachable states and up to 97 marks. Repeated east steps reach all states. Other free turns reset to a one-mark state. The bound is 3. |
| [adversarial.json](adversarial.json) | All 35 negative general inputs, each stored as its complete raw JSONL string under `certificate` with expected error under `expected`. Cases include a four-label loop that would pass if multiplicities were lost, false target and improvement claims, the exact and rounded benchmark gap, forged marks, uncovered directions, open pockets and an invalid unreachable row. |
| `verify.py --self-test` | Embedded inputs in `tests()` reproduce four successful legacy checks, short-walk counts and 13 rejected mutations. |
| [example.json](example.json), [r6.json](r6.json) | `--example` regenerates the first file. The respective bounds are $2699/1000$ and $2691/1000$. Radius six has 393,760 states and 866,858 edges. Its maximum ratio is $254873794533/94731567605$. |
| [reject-empty.json](reject-empty.json), [reject-invalid.json](reject-invalid.json), [reject-extra.json](reject-extra.json) | Empty object, malformed JSON and an unexpected field. |

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)

OpenAI Codex (GPT-6) assisted with mathematical analysis, implementation, testing and writing. See the [development record](trace.txt). Original code is licensed under Apache-2.0. Original text and data are licensed under CC BY 4.0.
