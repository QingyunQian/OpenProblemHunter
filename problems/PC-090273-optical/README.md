# PC-90273 · Bounded optical entropy variance at every fixed squeezing

[Qingyun Qian](https://github.com/QingyunQian) · The Hong Kong University of Science and Technology (Guangzhou)

[Question #2654](https://github.com/OpenRSI-Foundation/physics-commons/issues/2654) · [Proof](proof.md) · [Research log](log.md) · [Timed excerpts](trace/README.md)

**Claimed full solution.** In the alternating Haar optical chain, at every fixed finite squeezing $`s>0`$ the entropy variance is bounded above uniformly in depth. Together with the positive liminf in [#2756](https://github.com/OpenRSI-Foundation/physics-commons/issues/2756) this settles both inequalities. The constants can depend on $s$. The proof uses the phase estimates of [#2838](https://github.com/OpenRSI-Foundation/physics-commons/issues/2838), including its equation (4) at deterministic comparison weights. Those earlier results are by Xinglang Zhang and Zhiqing Cui.

## How to check the argument

1. Section 1 gives two estimates for conjugation by an independent segment. The centred diagonal entry estimate also handles rough input diagonals.
2. Section 2 selects deterministic weights and proves the full gradient bootstrap $`\sup_j \|\nabla d_j\|_\infty \lesssim_t R^{-1}`$ from the exact quadratic forcing bound of $`M_z(x, y)`$, coupling-based Hölder modulus ($`\eta(t)`$), Duhamel gradient-kernel convolution with explicit $`(1-t^2)^{-1}`$ dependence, and forward Duhamel induction.
3. Section 3 separates the initial part of each suffix from its remainder, proving the local commutator Schatten estimate $`\bigl\|\|[B, \operatorname{diag} f]\|_{S_p}\bigr\|_{L^8} \lesssim w\|\nabla f\|_p`$ ($`p=2,4`$) and the dyadic approximation bound (7).
4. Section 4 derives the conditional mean and fluctuation bounds (9)–(10) via block-wise trace cancellations, single-gate $L^4$ Hilbert-space martingale differences (conditioned on the suffix $`\mathcal{F}_j`$ before taking outer expectation), and backward $\delta L$ Volterra absorption.
5. Section 5 derives the Sylvester log-determinant expansion, conditional martingale variance bounds, exact block cancellation $`\operatorname{Tr}(K_{aa}C_a) - \frac{1}{2}\operatorname{Tr}(K_{aa}X_a K_{aa}X_a) = \frac{1}{2}\operatorname{Tr}(H_a C_a) - \frac{1}{2}\operatorname{Tr}(J_{aa}X_a J_{aa}X_a)`$ giving $`\operatorname{Var} F_0 = O(1)`$ in (11), and summarizes the four structural properties of the 1D brickwall circuit separating it from general co-isometries. Section 6 spells out the phase theorem inputs and how the two sources of variance combine.

The proof is analytic. The optional command `python3 -IB check.py` checks the local rational identities at four squeezing parameters including $t=9999/10000$, 625 cases each. It does not test the asymptotic bounds. Only the Python standard library is needed.

Research, derivation and writing used OpenAI GPT-6 in Codex. Original text and data are CC BY 4.0. Original code is Apache-2.0.
