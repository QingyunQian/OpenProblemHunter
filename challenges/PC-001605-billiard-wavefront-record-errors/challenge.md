# [Challenge] PC-1605: `settled[0]` falsely claims circular/ellipsoidal wavefront density for every interior point and cites a non-existent locator in Thomine (2020)

### Problem

PC-1605

### Challenge type

Best known result or record line is wrong: misses a better published result, or relies on one published after the problem's freeze date

### Description

`PC-1605`'s sole `settled` entry (`settled[0]`, citing `https://doi.org/10.5802/ahl.42` with `locator: "Sec. 2.3.1, Proposition 2.6"`) asserts: *"Thomine (2020) proves Keplerian shear for integrable billiards in Euclidean balls and ellipsoids; as noted by AIM Entry 251 (Oct 2026), this yields wavefront density for integrable circular/ellipsoidal tables via a marginal reduction, but not for general smooth non-integrable domains."* This record line contains **three independent mathematical and bibliographic errors**:

1. **Mathematically false under `PC-1605`'s own definition ("every interior $P$"):** `PC-1605` asks for tables $\Omega$ such that **every** interior point $P \in \Omega$ satisfies $\lim_{t\to\infty}\sup_{x\in\overline\Omega}\operatorname{dist}(x, W_t(P)) = 0$. **No circular disk and no non-circular ellipse satisfies this property:**
   - On **every circular disk** $D_R = \{x \in \mathbb{R}^2 : |x| < R\}$, launching from the interior center $P = (0,0)$ produces radial reflections $W_t(0) = \{x : |x| = r(t)\}$ with $r(t) = R - |t \bmod 2R - R| \in [0, R]$, so $\sup_{x\in\overline{D_R}}\operatorname{dist}(x, W_t(0)) = \max(r(t), R - r(t)) \ge R/2 > 0$ **for every $t \ge 0$** (and $W_{2kR}(0) = \{0\}$ with $\sup\operatorname{dist} = R$ for all $k \ge 1$).
   - On **every non-circular ellipse** $E_{a,b} = \{(x,y) : x^2/a^2 + y^2/b^2 < 1\}$ ($a > b > 0$, focal half-distance $c = \sqrt{a^2 - b^2}$), launching from either interior focus $P = F_+ = (c,0)$ satisfies the exact focal-reflection law and constant optical path length $|F_+ Q| + |Q F_-| \equiv 2a$ for every $Q \in \partial E_{a,b}$, so every ray refocuses simultaneously at $F_-$ at $t = 2a$ and back at $F_+$ at $t = 4a$: $W_{2ka}(F_+) = \{((-1)^k c, 0)\}$ for every integer $k \ge 1$, giving $\sup_{x\in\overline{E_{a,b}}}\operatorname{dist}(x, W_{2ka}(F_+)) = a + c > 0$ along $t_k = 2ka \to \infty$.
2. **Non-existent locator in Thomine (2020):** `settled[0]` lists `locator: "Sec. 2.3.1, Proposition 2.6"` for Thomine (2020), *Annales Henri Lebesgue* 3, 649–676 (`doi:10.5802/ahl.42`). In the published article, **Section 2 has no subsections at all and ends at Proposition 2.4** — neither `Sec. 2.3.1` nor `Proposition 2.6` exists. The ball-billiard Keplerian-shear result is **Section 3.3.1, Proposition 3.7** (pp. 660–661, explicitly beginning *"If we exclude trajectories which go through the origin..."*), and the affine-torus-bundle unique-ergodicity theorem is **Section 3.4.1, Theorem 3.9** (p. 663).
3. **Factual overstatement of both Thomine (2020) and AIM Entry 251:** Thomine (2020) proves Proposition 3.7 only for Euclidean balls $B^D$ (excluding origin-passing trajectories) and gives only a one-sentence unproved remark for ellipsoids on p. 661 (*"A similar proof applies to the billiard in an ellipsoid..."*). Moreover, AIM Entry 251 (`251-disk-wavefront-density.md`, commit `24edaadc6b`, 2026-10-15) treats **only the circular disk with the center explicitly excluded** ($P \in \operatorname{int} D \setminus \{0\}$, noting *"with no central-source assertion"* and *"this is not human peer review or Lean verification"*), does **not** prove or treat ellipsoids, and `PC-1605`'s own cited survey `clopen.solutions/OP-00515` explicitly keeps the noncentral disk problem marked **Open** (*"which AIM notes is not itself the result asked for. The reduction is in AIM's AI review and has not been checked here"*), while `PC-1605`'s own `restated as open` source Tabachnikov (`arXiv:2602.12896`) explicitly states *"Even the case of a round circle is open."*

Please replace `settled[0]` with an accurate record entry and correct locator. Suggested minimal replacement wording for `settled[0]`:

> **`settled[0].text` (revised):** "Thomine (2020) proves Keplerian shear for the billiard in a Euclidean ball (excluding trajectories through the origin; Proposition 3.7) and establishes weak convergence for compatible affine tori bundles (Theorem 3.9), remarking without proof that a similar argument applies to ellipsoids. Neither circular disks nor ellipses satisfy PC-1605's all-interior-point property (fronts from a disk center $P = 0$ or an ellipse focus $P = F_\pm$ refocus periodically to a point); an unrefereed AI review in AIM Entry 251 (Oct 2026, marked unchecked by `clopen.solutions/OP-00515`) proposes a reduction to Theorem 3.9 for noncentral points $P \neq 0$ in a disk only, leaving both generic smooth convex tables and even checked wavefront density in circles/ellipses open."
>
> **`settled[0].locator` (revised):** `"Sec. 3.3.1, Proposition 3.7; Sec. 3.4.1, Theorem 3.9"`

This correction leaves `PC-1605`'s main open conjecture (Baire-generic smooth strictly convex planar tables, where circles and ellipses form a meager set) and its `status: "open"` completely intact (there are no accepted community solutions on `PC-1605`).

### Evidence and references

#### 1. Self-contained counterexamples (verified symbolically and numerically in `verify.py`)

1. **Circular disk $D_R$ at $P = (0,0)$:** Every unit-speed ray $(t\cos\theta, t\sin\theta)$ strikes $\partial D_R$ normally at $t = R$, reflects by $u_{\mathrm{ref}} = u_{\mathrm{in}} - 2(u_{\mathrm{in}}\cdot\hat n)\hat n = -u_{\mathrm{in}}$, and returns to $(0,0)$ at $t = 2R$. At every $t \ge 0$, $W_t(0) = \{x \in \mathbb{R}^2 : |x| = r(t)\}$ with $r(t) = R - |t \bmod 2R - R| \in [0, R]$, hence
   $$\sup_{x\in\overline{D_R}}\operatorname{dist}(x, W_t(0)) = \max\big(r(t),\, R - r(t)\big) \ge \frac{R}{2} > 0 \quad \forall t \ge 0,$$
   attaining $R$ at $t = 2kR$ and $t = (2k+1)R$. Direct 360-ray specular simulation at $t = 20R$ ($10$ round trips) refocuses to $(0,0)$ with max error $4.00 \times 10^{-16}$.
2. **Non-circular ellipse $E_{a,b}$ ($a > b > 0$, $c = \sqrt{a^2 - b^2}$) at focus $P = F_+ = (c,0)$:** For any boundary point $Q(\phi) = (a\cos\phi, b\sin\phi)$ with outward normal $N(\phi) = (b\cos\phi, a\sin\phi)$, direct algebra verified in SymPy yields:
   - $|Q(\phi) - F_+| = a - c\cos\phi$, $|Q(\phi) - F_-| = a + c\cos\phi$, hence $|F_+ Q(\phi)| + |Q(\phi) F_-| \equiv 2a$ identically independent of $\phi$;
   - Setting $u_{\mathrm{in}} = (Q - F_+)/|Q - F_+|$ and $u_{\mathrm{out}} = (F_- - Q)/|F_- - Q|$, the specular reflection residual $u_{\mathrm{in}} - 2\frac{u_{\mathrm{in}}\cdot N}{N\cdot N}N - u_{\mathrm{out}} \equiv (0,0)$ vanishes identically for all $(a,b,\phi)$.
   Therefore $W_{2ka}(F_+) = \{((-1)^k c, 0)\}$ for every integer $k \ge 1$, so $\sup_{x\in\overline{E_{a,b}}}\operatorname{dist}(x, W_{2ka}(F_+)) = a + c > 0$ (realized at the opposite major vertex $(\mp a, 0)$). A 50-digit 72-ray specular simulation on $(a,b) = (5,3)$ ($c = 4$) through $10$ bounces ($t = 20a = 100$) refocuses to $F_+ = (4,0)$ with max error $1.51 \times 10^{-41}$ and Hausdorff distance $a + c = 9.0$.

#### 2. Verified primary sources and catalog snapshot

- **D. Thomine**, *"Keplerian shear in ergodic theory"*, *Annales Henri Lebesgue* 3 (2020), 649–676, https://doi.org/10.5802/ahl.42 (PDF opened at https://ahl.centre-mersenne.org/item/10.5802/ahl.42.pdf):
  - Section 2 (pp. 652–655) contains Lemma 2.1 and Propositions 2.2–2.4 only; **no Sec. 2.3.1 and no Proposition 2.6 exist**.
  - Section 3.3.1, **Proposition 3.7** (pp. 660–661): proves Keplerian shear for $(T^1 B^D, \mu_D, (g_t))$, explicitly stating *"If we exclude trajectories which go through the origin..."*, followed by a single unproved sentence on p. 661 (*"A similar proof applies to the billiard in an ellipsoid, or the geodesic flow on a non-spherical ellipsoid"*).
  - Section 3.4.1, **Theorem 3.9** (p. 663): unique ergodicity / pushforward convergence on compact affine tori bundles.
- **AIM Open Applied Problems, Entry 251** (`251-disk-wavefront-density.md`, commit `24edaadc6b`, 2026-10-15, https://raw.githubusercontent.com/MColbrook/AIM/24edaadc6b/problems/251-disk-wavefront-density.md): poses the problem strictly for the unit disk with the center excluded ($P \in \operatorname{int} D \setminus \{0\}$, *"The center must be excluded because its fronts periodically refocus"*), explicitly states *"with no central-source assertion"* and *"this is not human peer review or Lean verification"*, and makes no claim for ellipsoids.
- **clopen.solutions OP-00515** (https://clopen.solutions/OP-00515/, cited on PC-1605 as `survey`): keeps the noncentral disk problem **Open**, explicitly noting *"AIM notes [Theorem 3.9] is not itself the result asked for. The reduction is in AIM's AI review and has not been checked here."*
- **B. Albach et al. (S. Tabachnikov section)**, *"Open problems in billiards and quantitative symplectic geometry"*, arXiv:2602.12896 (https://arxiv.org/abs/2602.12896, posted Feb. 2026; cited on PC-1605 as `restated as open`): *"Even the case of a round circle is open."*
- **E. Kang and O. Knill**, *"Density of wave fronts"*, *Math. Intelligencer* (2026), arXiv:2501.14611 (https://arxiv.org/abs/2501.14611; cited on PC-1605 as `posed`): explicitly notes in the discussion of Wiedersehen pairs that on ellipsoids *"not all wave fronts become dense"*.
- **Catalog snapshot audited:** `OpenRSI-Foundation/openrsi-physics` commit `742c28af8d0e150fa3a8535785bf1d32df3d883c` (2026-12-17T03:22:28Z), [data/commons_founding.json](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/742c28af8d0e150fa3a8535785bf1d32df3d883c/data/commons_founding.json).

### Verbatim excerpt from `commons_founding.json`

- `statement`:
  > "Let $\Omega$ range over bounded smooth strictly convex planar billiard tables with positively curved boundary. Use the $C^\infty$ topology on their boundary support functions $h_\Omega(\theta)=\sup_{x\in\Omega}x\cdot(\cos\theta,\sin\theta)$. For an interior point $P$, launch unit-speed rays in every direction at time zero and reflect them specularly at the boundary. Let $W_t(P)$ be the set of their positions at time $t$. Is there a residual set of tables (a set containing a countable intersection of open dense sets) for which every interior $P$ satisfies $\lim_{t\to\infty}\sup_{x\in\overline\Omega}\operatorname{dist}(x,W_t(P))=0$? This means that each ball in the table meets every sufficiently late front. This is the smooth planar version of Kang and Knill's Conjecture 3 with a Baire meaning of genericity."
- `settled[0]`:
  - `text`: `"Thomine (2020) proves Keplerian shear for integrable billiards in Euclidean balls and ellipsoids; as noted by AIM Entry 251 (Oct 2026), this yields wavefront density for integrable circular/ellipsoidal tables via a marginal reduction, but not for general smooth non-integrable domains."`
  - `url`: `"https://doi.org/10.5802/ahl.42"`
  - `locator`: `"Sec. 2.3.1, Proposition 2.6"`
