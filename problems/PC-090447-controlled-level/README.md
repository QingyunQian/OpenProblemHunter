# PC-90447 · Linear growth from a fixed target level and period

The [redacted original-session export](trace/original-session.jsonl) supplements the work log. See [event index](trace/README.md) for scope and omissions.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver\
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Proof](proof.md) · [Numerical controls](check_output.txt) · [Work log](log.md) · [Selected research events](trace/events.jsonl)

For every fixed $k\ge3,m\ge3$, and also for $k\ge4,m=2$, we prove $L(n,k,m)=\Omega(n)$. The proof uses a reversible binary counter split into two quadratic involutions, then a short cyclic list of bank operations. We count every clock and sample qubit. The entire controlled gate belongs to a finite 2-group with all Paulis.

This is a quantitative partial answer to [PC-90447](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90447). Qingyun Qian is also the proposer of [#3552](https://github.com/OpenRSI-Foundation/physics-commons/issues/3552). [Yuxuan Zhang's 16 December 2026 preprint](https://yuxuanzhang1995.github.io/assets/pdf/agentic/controlled-hierarchy-fixed-period-v1.pdf) already proves the qualitative dichotomy and gives a logarithmic lower bound. We do not claim priority for unboundedness. See also [Xu and Wang](https://arxiv.org/abs/2602.22201) for the Clifford target case.

## Reproduction

Use Python 3.10 or later with assertions enabled and the standard library, from this directory.

~~~sh
python3 -B verify.py > actual.txt
python3 -B audit.py >> actual.txt
diff -u check_output.txt actual.txt
~~~

The first program checks the clock masks, triangular dependencies, involutions, full tours and selected half-tours. It follows the entire counter orbit for $2\le r\le9$, and tests increments including overflow at three larger sizes. The second explicitly expands the nested commutator as a word and applies the forward and inverse bank operations on all selector and control branches for two small instances. These are finite controls. The theorem follows from the proof, with no numerical inference. The official problem is expert-reviewed. The proposal's small-matrix calibration script does not test an asymptotic family.

Original text and output under CC BY 4.0. Original software under Apache-2.0.
