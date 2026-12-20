# PC-3549 · Exponential Husimi excess on an extensively unstable spin orbit in a fixed energy window

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver\
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

In an explicit connected spin chain, an exact simple eigenstate has exponentially enhanced Husimi probability relative to the full microcanonical shell in a coherent-resolution tube around a period-2 pi orbit. There are at least L expanding directions. A stroboscopic subsystem contains a product of L horseshoes. A short linked-interval argument gives a shell of fixed total-energy width containing at least a constant times the Hilbert dimension divided by sqrt(L).

Existence in an engineered family, using extensive positive classical topological entropy as the chaos criterion. The eigenstate is enhanced on a larger invariant manifold that includes the orbit. This does not establish orbit-exclusive localization, thermal eigenstates, chaos of full Liouville measure or the result for a generic Bose-Hubbard ring.

[Proof](proof.md) · [Research log](log.md) · [Selected tool records](trace/events.jsonl)

## Verification

Read the proof for the general result. Checks singlet and coherent-state identities in 20 representations, finite penalty sums, the homoclinic integral and the linearized period map. The length-uniform estimates are analytic. Use Python 3.10 or later with assertions enabled.

~~~sh
python3 -B verify.py > actual.txt
diff -u check_output.txt actual.txt
~~~

## Sources

- [PC-3549](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3549)
- [Husimi scars in Bose-Hubbard systems](https://arxiv.org/abs/2212.12046)
- [Classical-orbit scars in spin chains](https://arxiv.org/abs/2408.10301)
- [Wildeboer et al., EPR scar construction](https://arxiv.org/abs/2209.05527)
- [Background on simple Melnikov zeros and transverse intersections](https://arxiv.org/abs/astro-ph/0203419)

Original text and data under CC BY 4.0. Original code under Apache-2.0.
