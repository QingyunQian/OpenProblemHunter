# PC-90484 · Separable decompositions for positive Werner word compressions

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver\
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Singh](https://research.shunyaekam.com/papers/coordinate-supports.pdf) established the endpoint PPT/sign criterion, rank-three obstruction and sharp sizes below. The new step is a separable decomposition for every positive coordinate compression. The Gram construction in the proof also covers unequal parameters and positive compressions of odd triples off the endpoint.

Project just one party of $m$ copies onto the span of a word set $S$. PPT and separability are equivalent for these filters. They hold exactly when every triple in $S$ has an even number of sites with three different symbols. The proof factors the compressed partially transposed operator by a random product vector with reciprocal amplitudes. Thus even an entangled-across-copies support of this kind on one side can be stripped off before applying a rank-two bound to the remaining copies. For $d=3,4$ the maximum certified word count is exactly $2^m$.

This excludes a class of witnesses at every copy count. A failing triple gives a rank-three negative vector. It does not imply rank-two distillability. The unrestricted capacity question remains open.

[Proof](proof.md) · [Research log](log.md) · [Selected tool records](trace/events.jsonl)

## Verification

Read the proof for the general result. Exact checks compare the product moment and the operator entry by entry and compute small maximum support sizes by clique recursion. Use Python 3.10 or later with assertions enabled.

~~~sh
python3 -B verify.py > actual.txt
diff -u check_output.txt actual.txt
~~~

## Sources\n\n- [Aryan Singh, Positive coordinate compressions of tensor powers of a partially transposed Werner state, 26 November 2026](https://research.shunyaekam.com/papers/coordinate-supports.pdf), Theorems 1–2 and Corollary 3.
- [T. S. Tomar, Equality cases and every-copy results for the Werner endpoint inequality](https://zenodo.org/records/23718037), Lemma 6.1.
- [Compression notes](https://github.com/anshM123/werner-npt-research/blob/main/compression-notes/NOTES.md), Propositions 11–12.

- [PC-90484](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90484)
- [Proposal #3614](https://github.com/OpenRSI-Foundation/physics-commons/issues/3614)
- [Tomar, Undistillability of Werner states from three, four and five copies](https://www.mefyi.com/papers/werner-states-copies/)
- [Song and Chen, two-copy inequality](https://arxiv.org/abs/2607.23416)
- [Related restricted witness results](https://github.com/anshM123/werner-npt-research)

Original text and data under CC BY 4.0. Original code under Apache-2.0.
