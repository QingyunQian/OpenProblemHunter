# PC-1730 · Polynomial joint cost of rank-truncated CC for a gap-dominated molecular class

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Physics Commons](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1730) · [Pinned statement](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/95f58999b1ead74c479e5d8ab19e7bd1d5e588a0/data/commons/p/86.json) · [Proof](submission/proof.md)

For occupied–virtual gap $\Delta$ and residual coefficient sum $B\le\Delta/(256L)$ with polynomial energy scales, take the least $m\ge1$ with $64B L^{-m}\le\epsilon$. Rank $\min(N,L-N,2m)$ suffices for absolute FCI energy error at most $\epsilon$ in polynomial time in size and inverse tolerance. The proof includes finite-precision iteration and a growing finite-basis Coulomb family with nonzero intersite double excitations.

This uses the explicit-class option in the problem. The smallness hypothesis tightens with size. The example uses a scaled basis and the target is FCI in the same basis. Generic single-reference systems and continuum accuracy are outside the claim.

## Verification

Rational rank comparisons and positive-definiteness tests bounding the ground energy in an invariant pair sector. The diagnostic model is separate from the Coulomb example. The problem uses expert review. These finite diagnostics supplement the proof.

Run from this directory with Python 3.10 or newer and assertions enabled.

```sh
python3 -I submission/check.py > replay.txt
diff -u check_output.txt replay.txt
```

[Recorded output](check_output.txt) · [Work log](log.md)

## Sources

[Lee et al.](https://arxiv.org/abs/2208.02199), [Hassan et al.](https://doi.org/10.1007/s00211-023-01371-x), [Bravyi, DiVincenzo and Loss](https://arxiv.org/abs/0707.1894).
