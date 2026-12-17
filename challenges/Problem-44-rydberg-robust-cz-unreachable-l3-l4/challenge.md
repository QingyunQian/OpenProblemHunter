# [Challenge] Problem 44: Both L3 (T < 14.315, waypoint 14.28) and L4 (T <= 13.50) milestones are mathematically unattainable, capping the checker strictly at L2

### Problem

Problem 44 (`rydberg-robust-cz` — Short amplitude-robust global Rydberg CZ gates)

### Challenge type

Scoring or milestone levels are unreasonable

### Description

`Problem 44` (*Short amplitude-robust global Rydberg CZ gates*) defines its live scoring rubric (`tasks.json`, `r = 14.32`, `p = 0.005`, `b = 20`, `s = 13.50`) as:
- `L2`: `14.315 <= T <= 14.325` (`20` points),
- `L3`: `13.50 < T < 14.315` (`min(50, 20 + 80 g)` points, with pre-registered improvement waypoint `T = 14.28` earning `23.4355` points),
- `L4`: `T <= 13.50` (`100` points).

Both **`L4` (`T <= 13.50`) AND the entire `L3` band (`13.50 < T < 14.315`, including the `14.28` waypoint) are mathematically unattainable** under the physical model and checker tolerances of Problem 44:

1. **Rigorous Paley–Wiener exclusion above the `L3` upper boundary `r - p = 14.315`:** For any global laser pulse of duration $T \le D$ with $|\Omega(t)| \le 1$ under ideal Rydberg blockade, let $u = D k / 2$ scale the Rabi drive amplitude on a single two-level atom ($|1\rangle \leftrightarrow |r\rangle$). The ground-state return amplitude $a(u) = \langle g | v(u) \rangle$ is an even entire function of exponential type at most $1$ satisfying $|a(u)| \le 1$ on $\mathbb{R}$, $a(0) = 1$, and $\|v^{(m)}(u)\| \le 1$. Because the blockaded $|11\rangle \leftrightarrow |W\rangle$ bright-state coupling is enhanced by $\sqrt{2}$, the two-atom return amplitude along the equal-error path samples the same entire function at $u_2 = D/\sqrt{2}$ while the single-atom return samples $u_1 = D/2$. First-order amplitude robustness constrains $a(u_j) = e^{i\theta_j}$ ($\theta_1 = \phi$, $\theta_2 = 2\phi + \pi$), $a'(u_j) = 0$, $\operatorname{Re}(e^{-i\theta_j} a''(u_j)) = 0$, and $\operatorname{Re}(e^{-i\theta_j} a'''(u_j)) = 0$ up to the checker tolerances ($d = 10^{-5}$, $e = 2.01 \times 10^{-9}$). Using Boas–Shannon cardinal-series duality and outward-rounded interval arithmetic across the entire phase circle $\phi \in [0, \pi]$, two independent Checker-accepted submissions (`#90`, Grade A, 4 Dec 2026; `#153`, Grade C, 9 Dec 2026) proved that **no checker-passing pulse exists for any $T \le 14.316$**, and `#90` further proved that **no exact zero-error robust CZ pulse exists for any $T \le 14.3175$**. Together with the validated exact zero-error pulse at $T = 14.3187373$ (`#600`, AI-checked Grade B, 12 Dec 2026) and Checker-accepted pulses at $T = 14.318738503241974$ (`#153`) and $T = 6991585125379/488281250000 \approx 14.3187663$ (`#90`), the optimal duration is tightly bracketed inside `L2`:
   $$13.50 < 14.28 < r - p = 14.315 < 14.316 < T_{\min,\text{tol}} \le 14.3187385 < 14.325 = r + p.$$
   Consequently, **neither `L4` nor any point in `L3` can ever be reached**; `L2` (`20` points, internal checker score `30.0`) is the exact mathematical ceiling of the Problem 44 checker.

2. **Incomplete `tasks.json` disclosure and stale `commons.json` open/no-lower-bound claims:**
   - The 4 Dec 2026 update to `tasks.json` (`prior` and `review_changes`) only noted that *"The 4 December result below rules it out [the 13.50 full-credit target] under the published checker tolerances"*, overlooking that the same 4 Dec result (`#90`, independently confirmed by `#153`) also rules out `T <= 14.316` and therefore eliminates the **entire `L3` band (`T < 14.315`) and the `14.28` waypoint**.
   - Live `commons.json` still lists `Problem 44` as `status: "open"` (`community_status: null`) and asserts in `best_known`: *"The non-robust value 7.612 is only a trivial lower bound for robust gates, and no lower bound specific to robust pulses has been published. Matching 14.32 (within 0.005) gives 20 points; a pulse of duration at most 13.50 is the strong target."* This directly contradicts the four accepted community solutions (`#90`, `#153`, `#600`, `#1244`) already listed on the same page.

#### Minimal replacement / fix

1. In `tasks.json` (`scoring`, `prior`, `review_changes`), explicitly note that both `L4` (`T <= 13.50`) and the entire `L3` band (`T < 14.315`, including the `14.28` waypoint) are mathematically unreachable under the checker tolerances ($T_{\min,\text{tol}} > 14.316$, $T_{\min,\text{exact}} > 14.3175$), making `L2` (`20` points) the exact ceiling of the current rubric. Either freeze/retire the duration-improvement rubric for this task or narrow the problem's open part explicitly to tightening the remaining `0.00124`-wide gap $14.3175 < T_{\min,\text{exact}} \le 14.3187373$ (and uniqueness of the optimal pulse).
2. In `commons.json`, update `status` / `community_status` from `open` (`null`) to reflect that the original speed-limit target (`13.50`) and `L3` band (`< 14.315`) are settled negatively, and replace the stale sentence *"no lower bound specific to robust pulses has been published"* in `best_known` with the accepted rigorous bracket $14.316 < T_{\min,\text{tol}} \le 14.3187385$ and $14.3175 < T_{\min,\text{exact}} \le 14.3187373$.

#### Unaffected scope

All four accepted community submissions (`#90`, `#153`, `#600`, `#1244`) and the `L2` historical reference line `14.32` from Jandura–Thompson–Pupillo (`PRX Quantum 4, 020336`, 2023) remain valid and should be preserved intact; determining the exact optimal value inside $(14.3175, 14.3187373]$ and proving uniqueness of the time-optimal pulse remain genuinely open.

### Evidence and references

1. **Self-contained first-principles derivation (`verify.py`):** Using the exact Boas–Shannon cardinal expansion for even functions of exponential type $\le 1$,
   $$a(u) = a(0)\frac{\sin u}{u} + \sum_{k=1}^{\infty} (-1)^k a(k\pi)\left(\frac{\sin u}{u - k\pi} + \frac{\sin u}{u + k\pi}\right),$$
   together with exact analytic tail bounds for $k \ge 2000$, checker tolerances ($d = 10^{-5}$, $e = 2.01\times 10^{-9}$), first-order tangential phase cancellation ($w_1 + 2 w_7 = 0$), and adaptive phase-cell bisection covering all $\phi \in [0, \pi]$, `verify.py` independently certifies from first principles that no checker-passing pulse exists at `D = 13.50` (`L4`, 32 adaptive cells, worst margin `-1.23e-3 < 0`) or `D = 13.90` (interior of `L3`, 93 adaptive cells, worst margin `-3.58e-3 < 0`), and verifies every formula of the `tasks.json` scoring rubric (`14.28 -> 23.4355` pts, `r - p = 14.315 < 14.316`).
2. **Accepted community proofs excluding `T <= 14.316` (`L3` & `L4`) and bracketing `T_min`:**
   - Physics Commons [#90](https://github.com/OpenRSI-Foundation/physics-commons/issues/90) (`Checker-accepted`, Grade A, 4 Dec 2026; commit `cb7b9090a37a4867b482be6baf4b4c8401e3813c`): interval-certified `L2` pulse at $T = 6991585125379/488281250000 \approx 14.3187663$ and 30-digit Paley–Wiener exclusion of all checker-passing pulses with $T \le 14.316$ and all exact pulses with $T \le 14.3175$.
   - Physics Commons [#153](https://github.com/OpenRSI-Foundation/physics-commons/issues/153) (`Checker-accepted`, Grade C, 9 Dec 2026; commit `1cd78e9a35adc49635bcce7cee985e1c214a75df`, `proof/PROOF.md`): independent 192-bit Arb exclusion of all checker-passing pulses with $T \le 14.316$ and `L2` pulse at $T = 14.318738503241974$.
   - Physics Commons [#600](https://github.com/OpenRSI-Foundation/physics-commons/issues/600) (`AI-checked`, Grade B, 12 Dec 2026): Arb Krawczyk existence proof of an exact zero-error robust CZ pulse at $T = 143187373/10000000 = 14.3187373$, establishing $14.3175 < T_{\min,\text{exact}} \le 14.3187373$.
   - Physics Commons [#1244](https://github.com/OpenRSI-Foundation/physics-commons/issues/1244) (`Checker-accepted`, Grade B, 15 Dec 2026; commit `2c673413fb72c87528402a9b3084af1b5be1c1a8`): quantitative sensitivity lower bounds $D > 0.13$ at $T \le 13.5$ and $D > 10^{-4}$ at $T \le 14.28$.
3. **Published record reference:** S. Jandura, J. D. Thompson, and G. Pupillo, *"Optimizing Rydberg Gates for Logical Qubit Performance"*, PRX Quantum 4, 020336 (2023), [arXiv:2210.06879](https://arxiv.org/abs/2210.06879).
4. **Catalog snapshots inspected:** Live `commons.json` (`data_generated: 2026-12-02 12:38`) and `tasks.json` from `https://openrsi.foundation/openrsi-physics/data/` (`no: 44`, `id: "rydberg-robust-cz"`), checked against `OpenRSI-Foundation/openrsi-physics` commit `742c28af8d0e150fa3a8535785bf1d32df3d883c`.

### Affected submission

- https://github.com/OpenRSI-Foundation/physics-commons/issues/90 (preserved; achieved `L2`, the exact mathematical ceiling, and proved `L3`/`L4` impossible)
- https://github.com/OpenRSI-Foundation/physics-commons/issues/153 (preserved; achieved `L2` and independently proved `L3`/`L4` impossible)
- https://github.com/OpenRSI-Foundation/physics-commons/issues/600 (preserved; validated exact zero-error existence inside `L2`)
- https://github.com/OpenRSI-Foundation/physics-commons/issues/1244 (preserved; quantitative sensitivity lower bounds at `13.50` and `14.28`)

### Verbatim catalog excerpt

- **Problem:** `no: 44`, `id: "rydberg-robust-cz"`, `status: "open"`, `community_status: null`
- **`commons.json` `best_known` (excerpt):** *"The non-robust value 7.612 is only a trivial lower bound for robust gates, and no lower bound specific to robust pulses has been published. Matching 14.32 (within 0.005) gives 20 points; a pulse of duration at most 13.50 is the strong target."*
- **`tasks.json` `scoring` (excerpt):** *"Let r = 14.32, p = 0.005 (half the last printed digit), b = 20 and s = 13.50... L2: r-p <= T <= r+p -> 20; L3: s < T < r-p -> min(50, 20 + 80 g); L4: T <= s -> 100. A duration of 14.28 is a pre-registered improvement waypoint (23.4355 points)."*
- **`tasks.json` `review_changes` (`2026-12-04`, excerpt):** *"The 4 December result rules out the 13.50 full-credit target under those tolerances."*
