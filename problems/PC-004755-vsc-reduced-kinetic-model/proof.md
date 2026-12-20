# PC-4755 · Conditional bright-mode scaling and finite-model comparisons

This replaces the headline claims and interpretation of the earlier manuscript. See the earlier version linked in README for the detailed model and solver derivation, particularly Eqs. (1)–(5). The present claim is partial.

## What a collective signal requires

For identical harmonic spectators with identical independent damping, the spectator response is scalar before coupling to the single cavity mode. Only the uniform direction $b=(1,\ldots,1)/\sqrt N$ couples to that mode. Orthogonal projection of the reaction coupling $c\ne0$ gives the bright weight
$$ f_{\rm coh}=|b^Tc|^2/\|c\|^2.$$
With no direct reaction–cavity coupling the change in the reaction self-energy is exactly $|b^Tc|^2(G_B-G_D)$, where $G_B$ is the dressed bright response and $G_D$ the unchanged spectator response. This follows by writing the spectator block of the coupled resolvent as $bb^T G_B+(I-bb^T)G_D$ and contracting on both sides with $c$.

If $c$ is supported on at most $k$ sites then
$$ |b^Tc|^2\le k\|c\|^2/N $$
by Cauchy–Schwarz, with equality for equal nonzero entries of the same sign on that support. Even without exact sparsity one may replace $k$ by $\|c\|_1^2/\|c\|_2^2$. At fixed collective splitting and fixed norm, on a band where the bright–cavity resolvent and dark response stay uniformly bounded, direct coupling proportional to $N^{-1/2}$ contributes a square term of order $1/N$ and a mixed term bounded by a constant times $\sqrt{k}/N$. Thus the entire change is $O(k/N)$ for $k\ge1$. A Lipschitz rate functional in this response norm inherits the bound with its Lipschitz constant. A uniform rate estimate near singularities or switching roots would require separate conditioning estimates.

Strictly local coupling gives $f_{\rm coh}=1/N$. A persistent shift through this mechanism requires an order-one bright projection (bounded away from zero), which is an input hypothesis. Extensive support alone is insufficient, as balanced opposite signs give zero projection. C1 and C2 set the coupling vector using the specified projection. Neither derives it from the chemistry. Even a nonvanishing projection cannot guarantee a nonzero change at every frequency.

## What is compared

The reduced SC-BSB calculation uses the effective bath spectrum and a small hierarchy with a self-consistent correction. Q1–Q7 compare it with larger truncated hierarchical equations of motion (HEOM) built using that same effective spectral density. Agreement tests the kinetic approximation within the bath model. M1 keeps one or two reactive molecules and a quantized cavity explicitly. M2 keeps an anharmonic spectator and cavity. Both use a **second-order nonsecular Bloch–Redfield** dissipator in a truncated system eigenbasis for the remaining baths. Solving that Liouvillian accurately cannot remove the weak-coupling approximation. Neither is an exact microscopic benchmark. Fock-space checks address a different error.

| Archived rate-ratio sample | Points | RMSE | Maximum relative deviation |
|---|---:|---:|---:|
| HEOM Q1–Q7 | 33 | 0.0285 | 12.88% |
| Q7 subset | 4 | 0.0143 | 2.68% |
| M1 BR2 | 20 | 0.0315 | 7.80% |
| M2 BR2 | 9 | 0.0352 | 9.89% |

These are descriptive errors on the reported grids, excluding the separate strong-coupling breakdown diagnostic. Classical C2 has only $R^2=0.3386$. The relevant outputs are [archived here](verification_output.txt) with corrected M1/M2 labels. This revision checked labels, numerical preservation and program syntax without repeating the expensive benchmark campaign. A nonperturbative explicit-molecule external reference and independent microscopic evidence of a macroscopic bright fraction remain open.
