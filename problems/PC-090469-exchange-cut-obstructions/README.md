# PC-90469 · A nine-pulse lower bound and cut constraints for the six-spin DFS CNOT

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver\
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Every exact implementation needs at least nine pulses. Numbering bonds from the control end, bonds 2 and 4 each occur at least twice, and bond 3 at least three times. If bond 5 occurs just once it is a full SWAP, the gauge operation is a SWAP up to phase, and bond 1 must occur on both sides of that pulse.

This leaves a gap to the known 22-pulse construction. The result gives no claim of optimal layer depth. Identity pulses can be deleted before applying the restrictions.

[Proof](proof.md) · [Research log](log.md) · [Selected tool records](trace/events.jsonl)

## Verification

Read the proof for the general result. The proof covers all continuous angles. Exact symbolic checks recover the projected spin factors, both bridge spectra, outer-cut survival probabilities and the unique nine-pulse count vector. Use Python 3.10 or later with assertions enabled.

~~~sh
python3 -B verify.py > actual.txt
diff -u check_output.txt actual.txt
~~~

## Sources

- [PC-90469](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90469)
- [Proposal #3689](https://github.com/OpenRSI-Foundation/physics-commons/issues/3689)
- [Fong and Wandzura, DFS convention and construction](https://arxiv.org/abs/1102.2909)
- [QArena exchange-only CNOT benchmark](https://qarena.ai/b/eocnot)

Original text and data under CC BY 4.0. Original code under Apache-2.0.
