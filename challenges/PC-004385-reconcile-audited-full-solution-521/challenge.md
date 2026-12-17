# [Challenge] PC-4385: Reconcile `status: "open"` and truncated `still_open` with accepted Audited Grade-A full solution `#521`

### Problem

PC-4385

### Challenge type

Best known result or record line is wrong: misses a better published result, or relies on one published after the problem's freeze date

### Description

The catalog entry for `PC-4385` still carries `status: "open"`, and its `still_open` field still repeats only an unreconciled, truncated background sentence (*"In pure planar N=4 super-Yang-Mills and pure N=8 supergravity effective field theories, applying a discrete R-symmetry projection and six-point scalar parity on a special collinear locus where three-particle factorization channels go on shell simultaneously eliminates regular six-point remainders…"*). Yet the exact target asked by `PC-4385`'s `statement` — *"Derive the exact closed-form all-order nonlinear functional master identity in the mixed- and triple-trace sectors that generates these coupled Wilson-coefficient relations and proves the common exponential form to all orders"* — has already been resolved by accepted submission **`#521`** (`Claim: full solution`, **`status: Audited`**, **`grade: A`**), which is already listed as `settled[0]` on `PC-4385`'s own page.

Specifically, `#521` applies the collinear scalar-parity and discrete $R$-symmetry projection of `arXiv:2610.02124` colour-structure by colour-structure in $SO(N)$ $\mathcal{N}=4$ Einstein–Yang–Mills EFT, deriving both closed-form all-order nonlinear functional master identities:

- **Mixed-trace sector:** $(a+c)\,F^{\mathrm{DT}}(s,a+c)\,F^{\mathrm{ST}}(a,c) = (s+a)\,F^{\mathrm{DT}}(s,a)\,F^{\mathrm{ST}}(s+a,c) + (s+c)\,F^{\mathrm{DT}}(s,c)\,F^{\mathrm{ST}}(s+c,a)$,
- **Triple-trace sector:** $(x_2+x_3)\,F^{\mathrm{DT}}(x_1,x_2+x_3)\,F^{\mathrm{DT}}(x_3,x_2) - (x_1+x_2)\,F^{\mathrm{DT}}(x_1,x_2)\,F^{\mathrm{DT}}(x_3,x_1+x_2) + (x_1+x_3)\,[F^{\mathrm{DT}}(x_3,x_1) - F^{\mathrm{DT}}(x_1,x_3)]\,F^{\mathrm{DT}}(x_1+x_3,x_2) = 0$,

and proves that on the gravitational branch ($\kappa \neq 0$) these force to all orders $F^{\mathrm{ST}}(s,t) = -\frac{g^2}{st}e^E$ and $F^{\mathrm{DT}}(s,t) = -\frac{\kappa^2}{s(1+\hat{b}_{0,0} s)}e^E$ with $E = \sum_{r\ge 1} \frac{4^r \hat{b}_{2r,2r}}{2r+1}(s^{2r+1}+t^{2r+1}+u^{2r+1})$, reproducing all $40$ nontrivial coupled Wilson-coefficient relations of `arXiv:2610.12318` (and independently verified symbolically in `verify.py`). Leaving `status: "open"` and an unmodified, truncated `still_open` prompt directly contradicts the accepted `Audited` Grade-A full solution recorded on the same page (mirroring upheld record-reconciliation challenges `#1377` and `#1378`).

Please reconcile `PC-4385`'s `status` (updating from `"open"` to `"partially_resolved"` or `"resolved"` per the catalog's policy for `Audited` Grade-A results pending external expert confirmation) and replace `still_open` to acknowledge `#521` and explicitly state only the genuinely remaining extensions disclosed in `#521`'s own notes. Suggested minimal replacement wording for `still_open`:

> **Still open (revised):** "Accepted Audited (Grade A) submission `#521` derives the exact all-order mixed-trace and triple-trace functional master identities for $SO(N)$ 4D $\mathcal{N}=4$ Einstein–Yang–Mills EFTs under the collinear discrete $R$-symmetry and six-point scalar-parity projection, proving that the gravitational branch ($\kappa \neq 0$) takes the common exponential form $F^{\mathrm{ST}} = -(g^2/(st))e^E$, $F^{\mathrm{DT}} = -\kappa^2[s(1+\hat{b}_{0,0}s)]^{-1}e^E$ to all orders (pending independent external expert confirmation). Remaining open directions beyond `#521`'s proved scope are: (i) the sufficiency direction (establishing which family members admit consistent generic six-point and higher-point tree completions), (ii) the non-gravitational Type-I branch ($\kappa = 0$), and (iii) extensions to the $\operatorname{tr}(T^3)\operatorname{tr}(T^3)$ sector and $U(N)$ colour."

This reconciliation preserves the original `statement`, `#521`'s contributor credit, `Audited` status, and Grade `A`, and removes the contradiction between `settled[0]` and `status`/`still_open`.

### Evidence and references

#### 1. Independent symbolic verification of `#521`'s all-order master identities (`verify.py`)

1. **Exact all-order cocycle and rational cancellation:** For any odd generating power series $h(x) = \sum_{r\ge 1}\frac{4^r \hat{b}_{2r,2r}}{2r+1} x^{2r+1}$ and $E(x,y) = h(x) + h(y) + h(-x-y) = h(x) + h(y) - h(x+y)$, SymPy confirms identically that:
   - $E(s,a+c) + E(a,c) \equiv E(s,a) + E(s+a,c) \equiv E(s,c) + E(s+c,a)$,
   - $E(x_1,x_2+x_3) + E(x_3,x_2) \equiv E(x_1,x_2) + E(x_3,x_1+x_2) \equiv E(x_3,x_1) + E(x_1+x_3,x_2) \equiv E(x_1,x_3) + E(x_1+x_3,x_2)$,
   - Factoring out the common exponential, both the mixed-trace and triple-trace master identity residuals simplify **identically to $0$** on $F^{\mathrm{ST}}(s,t) = -\frac{g^2}{st}e^{E(s,t)}$ and $F^{\mathrm{DT}}(s,t) = -\frac{\kappa^2}{s(1+\hat{b}_{0,0}s)}e^{E(s,t)}$.
2. **Order-by-order necessity check:** Expanding generic crossing-symmetric low-energy series $F^{\mathrm{ST}}(x,y) = -\frac{1}{xy} + a_{0,0} + a_{1,0}(x+y) + a_{2,0}(x+y)^2 + a_{2,1}xy + \cdots$ and $F^{\mathrm{DT}}(x,y) = -\frac{1}{x} + b_{0,0} + b_{1,0}x + b_{2,0}x^2 + b_{2,2}y(x+y) + b_{3,0}x^3 + b_{3,2}xy(x+y) + \cdots$ on the $\kappa \neq 0$ branch and imposing `#521`'s mixed-trace and triple-trace functional master identities uniquely forces $a_{0,0} = 0$, $a_{1,0} = b_{2,2}$, $a_{2,0} = a_{2,1} = 0$, $b_{1,0} = -b_{0,0}^2$, $b_{2,0} = b_{0,0}^3$, and $b_{3,2} = -b_{0,0}b_{2,2}$, matching the exact exponential expansion.

#### 2. Verified primary sources and catalog snapshot

- **Accepted submission `#521`** (https://github.com/OpenRSI-Foundation/physics-commons/issues/521, accepted with `status: Audited`, `grade: A`, `Claim: full solution`; official `Schuture` verdict: *"It has been accepted for PC-4385 with the status Audited and will be listed with contributor credit"*; materials at https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/PC-4385 and `OpenPhysics-Bench/physics-commons-contributions/solutions/PC-004385/i521`).
- **Primary source `arXiv:2610.12318`** (https://arxiv.org/abs/2610.12318, `Draft3.tex`, Abstract, Eq. `eq:intro-seeds`, and Section 7; cited on PC-4385 as `restated as open`): derives the mixed- and triple-trace constraints order-by-order through $a_{7,q}$ and $b_{8,q}$ and poses the all-order functional master-identity proof that `#521` resolves.
- **Maintainer precedents:** Upheld record-reconciliation challenges `#1377` (`PC-307`, https://github.com/OpenRSI-Foundation/physics-commons/issues/1377) and `#1378` (`PC-277`, https://github.com/OpenRSI-Foundation/physics-commons/issues/1378).
- **Catalog snapshot audited:** `OpenRSI-Foundation/openrsi-physics` commit `742c28af8d0e150fa3a8535785bf1d32df3d883c` (2026-12-17T03:22:28Z), [data/commons_founding.json](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/742c28af8d0e150fa3a8535785bf1d32df3d883c/data/commons_founding.json) and [data/commons_contributions.json](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/742c28af8d0e150fa3a8535785bf1d32df3d883c/data/commons_contributions.json).

### Verbatim excerpt from `commons_founding.json`

- `status`: `"open"`
- `statement`:
  > "In pure planar N=4 super-Yang-Mills and pure N=8 supergravity effective field theories, applying a discrete R-symmetry projection and six-point scalar parity on a special collinear locus where three-particle factorization channels go on shell simultaneously eliminates regular six-point remainders and yields closed quadratic functional master equations fixing the all-order exponential form of the four-point amplitudes. When six-point supersymmetry Ward identities, tree-level factorization, and scalar parity are imposed instead on maximally supersymmetric coupled gauge-gravity effective field theories (four-dimensional N=4 Yang-Mills coupled to N=4 supergravity), order-by-order analyses through derivative orders a_{7,q} and b_{8,q} uncover nonlinear constraints mixing single-trace (a_{k,q}) and double-trace (b_{k,q}) four-gluon Wilson coefficients—requiring kappa^2 a_{0,0} = 0 and matching on the gravitational branch a common exponential generating factor F^{ST}(s,t) = -(g^2/(st)) e^E, F^{DT}(s,t) = -kappa^2 [s(1 + b_hat_{0,0} s)]^{-1} e^E shared by the heterotic string and infinite-spin-tower amplitudes. Derive the exact closed-form all-order nonlinear functional master identity in the mixed- and triple-trace sectors that generates these coupled Wilson-coefficient relations and proves the common exponential form to all orders."
- `still_open`:
  > "In pure planar N=4 super-Yang-Mills and pure N=8 supergravity effective field theories, applying a discrete R-symmetry projection and six-point scalar parity on a special collinear locus where three-particle factorization channels go on shell simultaneously eliminates regular six-point remainders…"
- `settled[0]`:
  > "Applying the collinear scalar-parity projection of arXiv:2610.02124 to each SO(N) colour structure gives closed functional master identities. Mixed sector: (a+c)F^DT(s,a+c)F^ST(a,c) = (s+a)F^DT(s,a)F^ST(s+a,c) + (s+c)F^DT(s,c)F^ST(s+c,a). Triple-trace sector: (x2+x3)F^DT(x1,x2+x3)F^DT(x3,x2) -…" (`url`: `https://github.com/OpenRSI-Foundation/physics-commons/issues/521`)
