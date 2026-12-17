# Independent Review of Physics Commons Submission #2067 (`PC-90162`)

- **Reviewed submission:** [Physics Commons #2067](https://github.com/OpenRSI-Foundation/physics-commons/issues/2067) (`[PC-90162] Solution: exact shadow scores and equality cases for a collective rotation after arbitrary diagonal phases`), pinned at `DelicateNorman/pc-90162@c7210b59039a241593bf4609a659d869c5adf838`.
- **Open problem:** [Physics Commons #1833](https://github.com/OpenRSI-Foundation/physics-commons/issues/1833) (`PC-90162`), pinned baseline `DelicateNorman/pc-open-questions-20261216@35d54b8c672430cfa514f366c099f01966461c9c/shadow`.
- **Verdict:** **Confirmed correct** (valid partial solution proving exact global optima and equality classifications over the two stated circuit families; the unrestricted $U(2^k)$ conjecture for $k \ge 8$ remains open, as accurately stated in `Claim: partial result`).

---

## 1. Problem Alignment & Literature Check

1. **Definition of the score (`#1833` vs `proof.md` lines 9–28):**
   - `#1833` defines $\mathcal P_k = \{I,X,Y,Z\}^{\otimes k}$, $\mathcal F_k = \{X,Y,Z\}^{\otimes k}$, $R_U(Q,P) = 2^{-k}\operatorname{Tr}(QUPU^\dagger)$, and
     $$S_k(U) = \sum_{P\in\mathcal F_k}\sum_{Q\in\mathcal P_k} 3^{k-\mathrm{wt}(Q)} R_U(Q,P)^2.$$
   - `proof.md` (lines 22–27) uses the exact same definition and benchmark $s_k = (3\cdot 5^k + 3^k - 6)/4$ (odd $k$), $(3\cdot 5^k - 3^k + 2)/4$ (even $k$), along with $d_k = (5^k + 3^k)/2 - (k \bmod 2)$.
2. **Scope honesty:**
   - `#2067` explicitly claims `partial result`, covering arbitrary $2^k$-parameter diagonal unitaries $D_f|t\rangle = f(t)|t\rangle$ ($|f(t)|=1$) followed by either $C_\theta = \exp(i\theta X^{\otimes k}/2)$ ($k \ge 5$) or $\Pi_L|t\rangle = |t + (|t|\bmod 2)\mathbf{1}\rangle$ (even $k \ge 6$), and explicitly notes that the general optimization over $U \in U(2^k)$ remains open.
3. **Literature verification:**
   - **Nie, Zhang, Wu, and Chen (`arXiv:2610.04621v2`):** Checked directly against the extracted PDF text. Theorem 2 (Eq. (8)) gives the exact Clifford optimum $s_k$; Theorem 4 and Appendix E establish finite-size optimality over $U(2^k)$ for $1 \le k \le 7$ (two-copy LP for $k \le 6$, three-copy SDP for $k = 7$) and conjecture optimality for all $k$ (§V); Proposition 7 and Eq. (27) give the dual-axis Clifford circuit $U_* = U_X U_Z = e^{i\pi X^{\otimes k}/4} e^{i\pi Z^{\otimes k}/4}$ attaining $s_k$ via the shift $x'_i = x_i + b + \eta a$, $z'_i = z_i + a$ ($\eta = k \bmod 2$).
   - **Wu et al. (`arXiv:2412.01850v1`):** Checked directly against the extracted PDF text; introduces the contractive unitary circuit for reducing operator size in two-sided classical shadows.

---

## 2. Line-by-Line Audit of `proof.md` (and `proof.pdf`)

### Section 1: Phase correlations (`proof.md` lines 57–98)
- **Derivative spectrum and character mean (lines 60–76):** With $h_x(t) = \overline{f(t)}f(t+x)$ and $\widehat{h}_x(r) = 2^{-k}\sum_t (-1)^{r\cdot t} h_x(t)$, $|h_x(t)|=1$ implies $\sum_r |\widehat{h}_x(r)|^2 = 1$ by Parseval, so $\Pr_x(r) = |\widehat{h}_x(r)|^2$ is a valid probability distribution on $\mathbb F_2^k$. Expanding $\mathbb E_{r\sim\Pr_x}(-1)^{s\cdot r}$ yields
  $$H_f(x,s) = 2^{-k}\sum_t f(t)\overline{f(t+x)f(t+s)}f(t+x+s) \in [-1,1],$$
  which is real and symmetric in $(x,s)$.
- **Quadratic phase sign rule (lines 72–77):** For $f_*(t) = (-1)^{\binom{|t|}{2}} = \prod_{i<j}(-1)^{t_i t_j}$, the discrete second derivative of $\sum_{i<j} t_i t_j \pmod 2$ in directions $(x,s)$ is $\sum_{i\ne j} x_i s_j \equiv |x||s| - |x\cap s| \pmod 2$. Thus for **disjoint** $x,s$ ($x \cap s = \varnothing$), $H_{f_* g}(x,s) = (-1)^{|x||s|} H_g(x,s)$ holds identically. (Our independent check also confirms this rule fails when $x \cap s \ne \varnothing$, e.g. $x=00011_2, s=00110_2$ gives $H_{f_*}=-1 \ne (-1)^4$.)
- **Pauli propagation and absence of interference at $C_\theta$ (lines 79–98):** Conjugating a full-support Hermitian Pauli $P(x,z)$ (where $z|_{\bar x} = \mathbf{1}$) by $D_f$ produces $\sum_r c_{x,z,r} P(x, z+r)$ with $|c_{x,z,r}|^2 = \Pr_x(r)$. Applying $C_\theta = \exp(i\theta X^{\otimes k}/2)$ fixes $(x,y)$ when $|y|$ is even and sends $(x,y)$ to $\cos\theta\,P(x,y) \pm \sin\theta\,P(\bar x, y)$ when $|y|$ is odd. Crucially, the $Z$-bitstring $y = z+r$ is unchanged by $X^{\otimes k}$, and $x \ne \bar x$ ($k \ge 1$), so distinct $r$ map to distinct output labels $y = z+r$ and cannot interfere at $C_\theta$. Hence
  $$S_k(C_\theta D_f) = \cos^2\theta\,S_k(D_f) + \sin^2\theta\,S_k(C_{\pi/2} D_f)$$
  is exact for every real $\theta$.

### Section 2: The diagonal score (`proof.md` lines 100–119)
- For fixed $x$ ($j=|x|$, $m=k-j$) and $r$ ($l=|r\cap\bar x|$), the $2^j$ full inputs $z$ with $z|_{\bar x}=\mathbf{1}$ each yield output weight factor $3^l$. Expanding $3^l = \prod_{i\in\bar x}(2 - (-1)^{r_i})$ over $s \subseteq \bar x$ and summing over $z$ and $r$ gives Eq. (1):
  $$S_k(D_f) = \sum_s 2^{k-|s|}(-1)^{|s|}\sum_{x\subseteq\bar s} H_f(x,s).$$
- For even $|s|$, $H_f(x,s)\le 1$ bounds the inner sum by $2^{k-|s|}$, attained by $f_*$. For odd $|s|$ with $\bar s\ne\varnothing$, symmetry $H_f(x,s)=H_f(s,x)$ and character orthogonality give $\sum_{x\subseteq\bar s} H_f(x,s) = 2^{k-|s|}\Pr_s(r|_{\bar s}=0) \ge 0$, attained with $0$ by $f_*$; for $s=\mathbf{1}$ (when $k$ is odd), the empty-complement sum is $H_f(0,\mathbf{1}) = 1$. Summing even weights yields $(5^k+3^k)/2 - (k\bmod 2) = d_k$, and equality requires $D(x,s)=0$ for all disjoint $(x,s)$ with $s$ even (plus $\sum_{x\subseteq\bar s} H_f(x,s)=0$ for odd $s\ne\mathbf{1}$).

### Section 3: A collective quarter turn (`proof.md` lines 121–173)
- For $j=|x|>0$, $y=z+r$ has $m-l$ ones on $\bar x$ and varies freely over $\mathbb F_2^j$ on $x$. Even-$|y|$ terms give $2^{j-1}3^l$; odd-$|y|$ terms flip $x \to \bar x$ and sum $3^{j-|y|_x|}$ over $|y|_x|\equiv m-l+1 \pmod 2$, yielding $(4^j - (-1)^{m-l}2^j)/2 = 2^{2j-1} - 2^{j-1}(-1)^{m-l}$.
- Since $(-1)^{m-l} = (-1)^m (-1)^{\bar x \cdot r}$ is precisely the $s=\bar x$ term in $3^l$, removing it gives Eq. (2):
  $$\frac{S_k(C_{\pi/2}D_{f_*}) - S_k(C_{\pi/2}D_f)}{2^{k-1}} = \sum_s 2^{-|s|}\sum_{x\subsetneq\bar s} (-1)^{|s|(1+|x|)} D(x,s).$$
- **Charging bound (lines 142–165):** For odd $s$ with $d=|\bar s|\ge 2$, under $r\sim\Pr_s^{(g)}$ and $W=|r\cap\bar s|$,
  $$\sum_{x\subsetneq\bar s} (-1)^{1+|x|} D(x,s) = 2^d\Pr(W=d) + (-1)^d D(\bar s, s),$$
  which is $\ge 0$ for even $d$. For odd $d\ge 3$, $D(\bar s,s) = 2\Pr(W\text{ odd}) \le 2\Pr(W=d) + 2\Pr(0<W<d)$, giving lower bound $-2\Pr(0<W<d)$. Meanwhile, counting edges across $(r\cap\bar s, \bar s\setminus r)$ gives
  $$\sum_{p\subseteq\bar s,\,|p|=2} D(p,s) = 2\mathbb E[W(d-W)] \ge 2(d-1)\Pr(0<W<d).$$
  Charging $2^{-|s|}/(d-1)$ against each $D(p,s) = D(s,p)$ uses the unique even-pair term $(x,s')=(s,p)$ (note $s\subsetneq\bar p$ since $d\ge 3$) at most once, where its coefficient in Eq. (2) is $2^{-|p|}=1/4$. For $k\ge 5$, $|s|\ge 1$ odd and $d=k-|s|\ge 3$ odd imply $k\ge 6$, so either $|s|=1, d\ge 5$ (price $\le 1/8 < 1/4$) or $|s|\ge 3, d\ge 3$ (price $\le 1/16 < 1/4$). Thus Eq. (2) is $\ge 0$ and equality forces $D(x,p)=0$ for all pairs $p$ and $x\subsetneq\bar p$.
- **Sharpness at $k=4$:** At $k=4, |s|=1, d=3$, the price $2^{-1}/(3-1)=1/4$ saturates the coefficient $1/4$. Our independent check confirms that dropping a single CZ gate ($g(t)=(-1)^{t_0 t_1}$) at $k=4$ leaves $S_4(C_{\pi/2}D_f) = s_4 = 449$ unchanged, proving that the hypothesis $k \ge 5$ for equality rigidity is sharp.
- **Identification with $s_k$ (lines 167–172):** Verified $f_*(t) = (-1)^{\binom{|t|}{2}} = i^{|t|}(-i)^{|t|\bmod 2}$, where $i^{|t|}$ is a tensor product of single-qubit $S$ Cliffords and $(-i)^{|t|\bmod 2}$ is $e^{-i\pi/4}e^{i\pi Z^{\otimes k}/4}$, so $S_k(C_{\pi/2}D_{f_*}) = S_k(U_*) = s_k$ by Nie et al., Proposition 7.

### Section 4: Rigidity of the phase (`proof.md` lines 174–196)
- From $D(e_i, p) = 0$ for all pairs $p \not\ni i$, every summand of $H_g(e_i, p)$ equals $1$, so $g(t+e_i)/g(t)$ (for $t_i=0$) depends only on $|t|\bmod 2$: $r_i(0)$ and $r_i(1)$. Path consistency $0 \to e_i \to e_i+e_j$ vs $0 \to e_j \to e_i+e_j$ yields $r_i(0)r_j(1) = r_j(0)r_i(1)$, giving Eq. (4): $g(t) = g(0)\, u^{|t|\bmod 2}\prod_i a_i^{t_i}$ with $u^2 = r_i(0)/r_i(1)$.
- Substituting Eq. (4) into the remaining losses shows $D(x,s) = 1 - \Re(u^2)$ when both $|x|,|s|$ are odd (and $0$ otherwise). For $k\ge 5$, choosing two distinct singletons forces $\Re(u^2)=1$, hence $u=\pm 1$, which is absorbed into $a_i$. This completely proves the first theorem at all angles $\theta$.

### Section 5: The parity-controlled permutation for even $k \ge 6$ (`proof.md` lines 198–268)
- For even $k$, $Lt = t + (|t|\bmod 2)\mathbf{1}$ satisfies $L = L^T = L^{-1}$. $\Pi_L$ maps Pauli labels $(x,y) \mapsto (Lx, Ly)$.
- Expanding $\prod_{i\notin Lx}(2 + (-1)^{(L(z+r))_i})$ over $A\subseteq\overline{Lx}$ and setting $s=LA$ yields Eq. (5):
  $$S_k(\Pi_L D_f) = \sum_{x\cap s=\varnothing,\ Lx\cap Ls=\varnothing} 2^{k+|x|-|Lx|-|Ls|}(-1)^{|s|}H_f(x,s).$$
- For nonempty disjoint $(x,s)$, $Lx\cap Ls=\varnothing$ holds iff either both $|x|,|s|$ are even, or both are odd with $s=\bar x$. In both regimes $(-1)^{|s|}H_{f_*}(x,s)=1$, so $f_*$ simultaneously maximizes every variable term.
- **Clifford equivalence to $U_*$ (lines 223–235):** $D_{f_*}$ maps $(x,z)\mapsto (x, z+Lx)$ up to signs; $\Pi_L$ maps this to $(Lx, Lz+x)$; output single-qubit $S$ gates add $Lx$ to $Lz+x$, yielding $(x+v_x\mathbf{1}, z+(v_x+v_z)\mathbf{1})$ where $v=(v_x,v_z)$ is the binary sum of input labels. Single-qubit conjugation swapping $Y \leftrightarrow Z$ turns $v\mapsto(v_x,v_x+v_z)$ into $v\mapsto(v_z,v_x)$, matching Nie et al. Eq. (27) for even $k$. Hence the maximum is $s_k$.
- **Equality classification (lines 236–268):** Within each parity $b = |t|\bmod 2$, even-even conditions $D(\{i,j\}, s)=0$ make $r_{ij,b} = g(t+e_i+e_j)/g(t)$ ($t_i=0, t_j=1$) well-defined and transitive ($r_{ij,b}r_{jl,b}=r_{il,b}$), factoring out $\prod_i a_i^{t_i}$ to leave a geometric weight factor, yielding $g(t) = c_b \prod_i a_{i,b}^{t_i}$ ($|t|\bmod 2 = b$). Odd-complementary conditions $D(x,\bar x)=0$ give $g(t)g(\bar t) = \text{const}$, i.e. $c_0^2\prod_i a_{i,0} = c_1^2\prod_i a_{i,1}$. Choosing $b_i^2 = a_{i,0}/a_{i,1}$ with $\prod_i b_i = c_1/c_0$ and $a_i = a_{i,0}/b_i$ reproduces $g(t) = c_0 \prod_i a_i^{t_i} b_i^{(Lt)_i}$ on both parities.

---

## 3. Author Replay & Independent Verification Results

All checks were executed on the remote compute server (`OPENBLAS_NUM_THREADS=1 nice -n 10`); full logs are recorded in `replay_output.txt`.

1. **Author script replay (`pc-90162`):**
   - `python3 -B verify.py`: exited 0; output matches `check_output.txt` byte-for-byte (`k=3..9` exact scores including $k=8$: `diagonal 198593`, `collective 291329`, `parity 291329`, plus irregular Gaussian-integer phases for $k=5..8$).
   - `python3 -B controls.py`: exited 0; output matches `controls.txt` byte-for-byte (charging price bound, $k=4$ boundary, and $k=6,8$ broken-CZ / CCZ controls).
   - `python3 -B compare.py candidate.py`: exited 0; output matches `compare.txt` byte-for-byte against the pinned `#1833` proposal checker at $k=5,8,9$.
   - `python3 -B candidate.py dual8.json`: exited 1 (`NO VIOLATION: score 291329; Clifford optimum 291329`), as stated in `#2067`.
2. **Independent from-scratch verification (`independent_check.py`, runtime 26.27s, exit 0):**
   - **Direct $2^k \times 2^k$ matrix trace (`Tr(Q U P U^dag)/2^k`):** Verified for $k=3,4,5$ across $D_f$, $C_\theta D_f$ ($\theta \in \{0, 0.37, \pi/4, \pi/2, 1.91\}$), $\Pi_L D_f$ ($k=4$), random diagonal phases, and a Haar-random $U \in U(2^4)$ ($S_4(U_{\text{Haar}}) = 382.09 < 449$).
   - **Exact arbitrary-precision integer/Fraction Pauli propagation ($k=3..8$):** Verified $d_k, s_k$, non-Clifford single-qubit local phases ($3+4i$, $4-3i$, etc.), output local phases $(Lt)_i$ at $k=6,8$, dropped-CZ and CCZ negative controls, and irregular Gaussian-integer phases. Confirmed the sharp $k=4$ boundary where dropping one CZ still attains $s_4 = 449$ under $C_{\pi/2} D_f$ while failing under $D_f$ and $\Pi_L D_f$ (and failing for all $k\ge 5$).
   - **Analytic-gradient L-BFGS-B adversarial search over all $2^k$ phases ($k=4,5,6,7$):** Analytic gradient verified against central finite differences (max error `4.29e-08`). Across multi-start optimizations over all $2^k$ unrestricted phases for $D_f$, $C_{\pi/2} D_f$, $C_{0.7} D_f$, and $\Pi_L D_f$ ($k=4,6$), zero runs exceeded the proved bounds ($353, 449, 1683, 2403, 8177, 11537, 40155, 59139$); for $k \ge 5$, all converged optima lay strictly inside the classified equality manifolds (`non_family = 0`), whereas at $k=4$ with $C_{\pi/2}$, `12/12` converged runs found non-product maximizers at $449$, confirming sharpness of $k \ge 5$.
   - **Proof lemma & large-$k$ checks:** Verified the non-disjoint failure of $(-1)^{|x||s|}$, the identity $(-1)^{\binom{|t|}{2}} = i^{|t|}(-i)^{|t|\bmod 2}$ ($|t|=0..24$), the strict charging bound $2^{-|s|}/(d-1) < 1/4$ ($5 \le k \le 60$), and Eq. (5)'s combinatorial sum equaling $s_k$ for all even $k=2..20$.
