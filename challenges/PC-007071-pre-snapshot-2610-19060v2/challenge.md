# [Challenge] PC-7071: Qualitative existence for all d ≥ 3 is already resolved by Castellano, Sekatski & Brunner arXiv:2610.19060v2 (1 Dec 2026) and accepted #458

### Problem

PC-7071

### Challenge type

Best known result or record line is wrong: misses a better published result, or relies on one published after the problem's freeze date

### Description

`PC-7071` (*Ontological model with no exclusive positive-probability preparation event for any pure state*) is still listed as `status: open`, asks in `still_open`:

> *"Can the model also have the following property for every pure ray $\psi$: for every measurable $D \subseteq \Lambda$ with $\mu_\psi(D) > 0$, there is another ray $\phi \neq \psi$ with $\mu_\phi(D) > 0$?"*

and completely omits **Castellano, Sekatski, and Brunner**, *"The cost of classically simulating quantum communication is as high as it could be"*, **`arXiv:2610.19060v2`** (posted **1 December 2026**, 16 days before the 17 December 2026 catalog snapshot `742c28af8d0e150fa3a8535785bf1d32df3d883c`), which—together with accepted community solution `#458` (`AI-checked`, Grade B, accepted 12 December 2026)—already resolves `PC-7071`'s qualitative existence question affirmatively in **every** finite dimension $d \ge 2$ (and in particular every $d \ge 3$):

1. **Direct ontological model from `arXiv:2610.19060v2` (Theorem 2, Sec. III.D, Appendix C):**
   For every finite dimension $d \ge 2$, Castellano, Sekatski, and Brunner construct a nested sequence of finite partitions $\{\mathcal{P}_k\}_{k \ge 1}$ ($\mathcal{P}_k = \mathcal{C}_{N_0 + k}$) of $\mathbb{CP}^{d-1}$ with shared-randomness weights $w_k = 2^{-k}$ and a recursive lower-envelope decoder $q_{f_E, k}(R) \in \Delta_s$ (Eqs. (27)–(37)) reproducing the exact Born rule $\sum_{k=1}^\infty 2^{-k} q_{f_E, k, b}(R_k(\psi)) = \mathrm{Tr}(E_b |\psi\rangle\langle\psi|)$ for every pure ray $\psi \in \mathbb{CP}^{d-1}$ and every finite-outcome POVM $E$ (in particular every orthonormal-basis measurement). Setting the countable ontic space $\Lambda := \bigsqcup_{k=1}^\infty \mathcal{P}_k$ with discrete $\sigma$-algebra $\Sigma = 2^\Lambda$, preparation measures $\mu_\psi(\{(k, R)\}) := 2^{-k}\mathbf{1}[\psi \in R]$, and response probabilities $\xi_E(b \mid (k, R)) := q_{f_E, k, b}(R)$ yields an exact prepare-and-measure ontological model on $\mathbb{C}^d$ satisfying both conditions of `PC-7071`:
   - **No exclusive positive-probability event for any pure ray (proof of zero singletons in Appendix C):** In Appendix C (Eqs. (C2)–(C4)), each chart $X_j$ is mapped via $z^{(j)}(\psi) = (u_i, v_i)_{i \neq j} \in \prod_{i \neq j} D_i^{(j)}$ (where $D_i^{(j)} = \{u^2+v^2 < 1\}$ for $i < j$ and $\{u^2+v^2 \le 1\}$ for $i > j$) and intersected with dyadic cubes $Q \in D_r$ of side $h = 2^{1-r}$. On every 2D factor box $I_u \times I_v$, the closest-to-origin coordinates $u_* = \inf_{I_u}|u| = m/2^{r-1}$ and $v_* = \inf_{I_v}|v| = n/2^{r-1}$ satisfy $0 \le m, n \le 2^{r-1} - 1$. By elementary mod-4 infinite descent, $m^2 + n^2$ can **never** equal $4^{r-1}$ for $0 \le m, n < 2^{r-1}$, so $u_*^2 + v_*^2 \neq 1$ for every dyadic box! Hence every cell $R = X_j \cap (z^{(j)})^{-1}(Q) \in \mathcal{C}_r$ is either empty (dropped) or satisfies $u_*^2 + v_*^2 < 1$ in every factor, thereby containing a nonempty open product of rectangles in $\mathbb{R}^{2d-2}$ and thus an **uncountable continuum** of distinct pure rays in $\mathbb{CP}^{d-1}$. Consequently, for any pure ray $\psi$ and any $D \subseteq \Lambda$ with $\mu_\psi(D) > 0$, countability of $\Lambda$ supplies an atom $(k, R) \in D$ with $\psi \in R$; picking any $\phi \in R \setminus \{\psi\}$ gives $\mu_\phi(D) \ge \mu_\phi(\{(k, R)\}) = 2^{-k} > 0$.
   - **Positive measure overlap for distinct pure states:** Any two distinct pure rays $\psi \neq \phi$ in the same level-1 cell $R_1 \in \mathcal{P}_1$ share the atom $(1, R_1)$ with $\mu_\psi(\{(1, R_1)\}) = \mu_\phi(\{(1, R_1)\}) = 1/2 > 0$, so $\mu_\psi$ and $\mu_\phi$ have measure overlap at least $1/2$ (not mutually singular).

2. **Double confirmation with accepted `#458`:**
   Even the verification report of `PC-7071`'s own accepted submission `#458` (`AI-checked`, Grade B, accepted 12 Dec 2026) explicitly flags this priority fact (*"qualitative existence for PC-7071 is already directly implied by `arXiv:2610.19060v2` (Dec 1, 2026)"*), while `#458` itself additionally provides an explicit countable **outcome-deterministic** model with universal pairwise overlap $\ge C_d(1-t)^{4d-2}$ in every $d \ge 2$. Yet `PC-7071`'s catalog entry still lists `status: open`, omits `arXiv:2610.19060v2` from `sources` and `settled`, and repeats the already-settled qualitative yes/no question in `still_open`.

#### Minimal replacement / fix

1. Add Castellano, Sekatski, and Brunner (`arXiv:2610.19060v2`, 1 December 2026) to `PC-7071`'s `sources` and `settled`, noting that its countable nested-partition exact simulation model directly answers `PC-7071`'s qualitative existence question affirmatively for all $d \ge 3$ (indeed all $d \ge 2$).
2. Update `PC-7071`'s `status` and `still_open` to reflect that the qualitative existence question is settled (both by `arXiv:2610.19060v2` and by `#458`), and if keeping the entry open for formalization or stronger properties, narrow `still_open` explicitly (e.g., to Lean 4 formal verification against the registered `exists_model_without_exclusive_events` target, or sharp quantitative/noncontextual/symmetry-constrained refinements).

#### Unaffected scope

Accepted submission `#458` (`AI-checked`, Grade B, providing an outcome-deterministic countable model with explicit pairwise overlap lower bound $C_d(1-t)^{4d-2}$, TV continuity $O_d(t \log(e/t))$, and explicit prefix-code expected length bounds beyond the qualitative stochastic model of `arXiv:2610.19060v2`) should remain listed with full credit and its stated stronger scope.

### Evidence and references

1. **Missed pre-snapshot primary source (directly opened):** R. Castellano, P. Sekatski, and N. Brunner, *"The cost of classically simulating quantum communication is as high as it could be"*, [arXiv:2610.19060v2](https://arxiv.org/abs/2610.19060) (posted 1 Dec 2026; Theorem 2 p. 3, Sec. III.D Eqs. (27)–(37), and Appendix C Lemma 10 / Eqs. (C1)–(C6)).
2. **Accepted community solution & verification report on PC-7071:** Physics Commons issue [#458](https://github.com/OpenRSI-Foundation/physics-commons/issues/458) (`AI-checked`, Grade B, accepted 12 Dec 2026; commit `c3325694d46c` of `DTitovAI/physics-commons-research`, `pc-7071/proof.md`; official verification report in `commons_contributions.json` explicitly noting `arXiv:2610.19060v2` implies qualitative existence for `PC-7071`).
3. **Catalog snapshot inspected:** `OpenRSI-Foundation/openrsi-physics` commit `742c28af8d0e150fa3a8535785bf1d32df3d883c` (2026-12-17T03:22:28Z), `data/commons_founding.json`, entry `PC-007071`.
4. **Standalone reproduction (`verify.py`):** Exhaustive exact integer check across $r = 1, \dots, 8$ ($65{,}536$ dyadic boxes at $r = 8$) verifying $m^2 + n^2 \neq 4^{r-1}$ (zero boundary singletons in Appendix C), numerical verification of the Eq. (C1) trace-distance diameter bound in $d = 3, 4$, and explicit simulation of the Sec. III.D recursive lower-envelope decoder on $d = 3$ qutrits confirming exact geometric $2^{-k}$ Born convergence ($L_1$ error $3.05 \times 10^{-5} = 2^{-15}$ at $k = 15$) and overlap $\ge 1/2$ between distinct rays in the same level-1 cell.

### Affected submission

https://github.com/OpenRSI-Foundation/physics-commons/issues/458 (preserved in full for its stronger outcome-deterministic and quantitative bounds)

### Verbatim catalog excerpt (`742c28af8d0e150fa3a8535785bf1d32df3d883c`)

- **id:** `PC-007071`
- **status:** `open`
- **statement:** *"Consider a Hilbert space \(\mathbb C^d\), \(d\ge3\), and a prepare-and-measure ontological model with measurable ontic space \((\Lambda,\Sigma)\), a probability measure \(\mu_\psi\) for each pure ray \(\psi\), and normalized response probabilities for each orthonormal-basis measurement. Their averages under \(\mu_\psi\) must reproduce the Born probabilities. Require positive measure overlap for at least one pair of distinct pure states, meaning that their two measures are not mutually singular. Can the model also have the following property for every pure ray \(\psi\): for every measurable \(D\subseteq\Lambda\) with \(\mu_\psi(D)>0\), there is another ray \(\phi\ne\psi\) with \(\mu_\phi(D)>0\)? Determine for which \(d\ge3\) such a model exists. The property rules out identifying any prepared ray with certainty from an event that can occur with positive probability under that preparation."*
- **still_open:** *"Can the model also have the following property for every pure ray \(\psi\): for every measurable \(D\subseteq\Lambda\) with \(\mu_\psi(D)>0\), there is another ray \(\phi\ne\psi\) with \(\mu_\phi(D)>0\)?"*
