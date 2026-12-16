# Work Log — PC-006238

1. **Problem Screening & Baseline Check:**
   - Verified zero prior public submissions for `PC-006238` (`PC-6238`) on `OpenRSI-Foundation/physics-commons`.
   - Retrieved and read the exact problem statement and primary double-copy / supergravity references (`1511.01740`, `1707.03234`, `1710.08796`, `1812.10434`, `2204.06547`, `2210.03146`, `2304.07392`).

2. **Counterexample Discovery & Special-Kähler Subtleties:**
   - Formulated Models 1A ($\mathcal{N}=1$ Einstein–Maxwell–Chiral with $f(\Phi) = 1 + \frac{c_4}{2}\kappa^2\Phi^2 + \dots$), 1B ($\mathcal{N}=2$ $n_V=1$ non-homogeneous prepotential $F$), and 2 ($\mathcal{N}=1$ pure chiral SUGRA with non-flat Kähler potential $K$).
   - Resolved a crucial special-Kähler subtlety in Model 1B: even at $c_4=0$, the period matrix has a quadratic term $\propto \bar z^2$, which initially suggested a contact term until exact $\mathbb{Q}(i)$ 256-component Lorentz tensor algebra established that $\langle F^+_{ab}(P)F^+_{cd}(-P)\rangle = -\frac{1}{4}(g_{ac}g_{bd}-g_{ad}g_{bc}+i\epsilon_{abcd})$ is 100% momentum-independent, causing $t$- and $u$-channel exchanges to cancel $C$ identically via $C-\frac{1}{2}A^2=0$, whereas the holomorphic deformation $c_4 z^4$ has $B=0$ and leaves $D-\frac{1}{2}B^2=\operatorname{diag}(0,-\frac{i}{2}c_4)\neq 0$ intact.

3. **225-Split Class-I & Class-II Exhaustion:**
   - Exhausted all $3\times 3\times 5\times 5 = 225$ four-point helicity splits for $h^L+h^R=(+1,+1,0,0)$.
   - Eliminated the two Class-I $4f\otimes 4f$ splits via exact unitarity positivity on $\operatorname{Res}_{s=0}\mathcal{M}_4(1_A^+,2_A^+,3_A^-,4_A^-)=0$, and proved $(T^1\varphi_{\mathrm{phys}})^\dagger(T^b v)\equiv 0$ to rule out massive two-derivative Higgsing channels.
   - Caught a subtle 4D complex-kinematics branch pitfall in Class-II partition `(-1,+1)` (`(0,0,0,2)\otimes(2,2,0,-2)`), explicitly constructing the BCJ-satisfying pair $(\mathrm{YM}+c_5\,\partial\varphi(F^+)^2)\otimes(\mathrm{YM}+\mu_R\tilde\varphi^3)$ reproducing $+[1\,2]^2$ while proving it necessarily forces $|c_5\mu_R|^2 > 0$ $s$-pole contamination in $\mathcal{M}_4(A^+,A^+,A^-,A^-)$.
   - Solved Orbit 1 ($F^3$) uniquely over $\mathbb{Q}$ and verified all four degree-6/degree-8 $F^3$ $s=0$ contamination identities plus $u=0$ branch mismatch over exact $\mathbb{F}_P$ ($P=10^9+7$).

4. **Certification & Audit:**
   - Built standalone pure-Python-3-stdlib `verify_all.py` covering all 6 verification stages and executed it remotely on a Linux x86_64 compute node (`python3 -IS verify_all.py`), capturing verbatim stdout (`6/6 STAGES PASSED (0 FAILURES)`) in `verification_output.txt`.
   - Drafted `proof.md`, `README.md`, and updated the monorepo root table; generated and audited the redacted trace.
