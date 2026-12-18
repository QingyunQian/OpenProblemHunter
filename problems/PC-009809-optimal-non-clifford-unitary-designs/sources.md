# Verified Sources Opened and Inspected

Every reference listed below was directly opened and inspected during this investigation:

1. **Lennart Bittel and Lorenzo Leone**, *Adaptively secure unitary designs with constant non-Clifford cost*, Physical Review Letters (May 2026), DOI: `https://doi.org/10.1103/9hcw-7fl6`, arXiv preprint: `https://arxiv.org/abs/2510.08129` (v2, full LaTeX source inspected).
   - Provided the exact definition of quantum-secure unitary $k$-designs (Definition 1), the Clifford dilution framework $C_1(U_t \otimes I_{n-t})C_2$ (Theorem 1, Lemma 8, and Appendix S.3.1), the $\tilde{O}(k^2 \log \varepsilon^{-1})$ unconditional upper bound (Corollary 1), the LWE-conditional $\tilde{O}(k)$ computationally bounded upper bound (Corollary 2), and the $\Omega(k)$ lower bound via magic compression and Bell-difference sampling ($12t + 10 \le k \implies$ trace distance $\ge 1/8 - 2^{-\Omega(n)}$, Theorem 2 / Appendix S.3.2).

2. **Lorenzo Leone, Salvatore F. E. Oliviero, Alioscia Hamma, Jens Eisert, and Lennart Bittel**, *Non-Clifford Cost of Random Unitaries*, PRX Quantum (2026), DOI: `https://doi.org/10.1103/25v1-my1x`, arXiv preprint: `https://arxiv.org/abs/2505.10110` (v3, full LaTeX source inspected).
   - Inspected for $t$-doped Clifford frame potential convergence ($t = \tilde{\Theta}(k^2)$ for random Haar/diagonal single-qubit doping), the exact stabilizer-state identity for the Clifford commutant trace, and the $\tilde{\Theta}(nk)$ lower bound for relative-error $k$-designs.

3. **Laura Cui, Thomas Schuster, Fernando G. S. L. Brandão, and Hsin-Yuan Huang**, *Unitary designs in nearly optimal depth*, arXiv: `https://arxiv.org/abs/2507.06216` (full LaTeX source inspected).
   - Inspected for the post-selected parallel formulation of adaptive $k$-query experiments and the 5-step measurable-error proof for PFC ensembles (Section 6.2, `sec: pf PFC`), which we generalized from the distinct-tuple subspace $\Pi_{\mathrm{dist}}$ to the $L$-linearly-independent subspace $\Pi_L$ with $A_{\mathrm{out}} F_{\mathrm{magic}} P_1 C_0$.

4. **Guoding Liu and Jonas Helsen**, *(Almost) quadruply optimal unitary designs in 1D*, arXiv: `https://arxiv.org/abs/2608.18650` (full LaTeX source inspected).
   - Inspected for magic-augmented Clifford circuits (`thm:MagicAugmented`) and the $O(nk \log k)$ relative-error $T$-gate construction in 1D.

5. **Gerard Aguilar, Sofiene Jerbi, Jens Eisert, and Lennart Bittel**, *Efficient learning of Clifford disentanglers and typical $t$-doped unitaries with exponentially more $T$ gates*, arXiv: `https://arxiv.org/abs/2609.27565` (abstract inspected).
   - Inspected to check state-of-the-art learning algorithms for $t$-doped Clifford unitaries.
