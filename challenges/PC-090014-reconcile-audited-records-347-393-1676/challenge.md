# [Challenge] PC-90014: Stale open record still lists proposer's 0.00762911 baseline as Record despite two Audited Grade-A improvements (#347, #393) and three further accepted records down to 0.00286651

### Problem

PC-90014

### Challenge type

Best known result or record line is wrong: misses a better published result, or relies on one published after the problem's freeze date

### Description

The catalog entry for **PC-90014** (*Optimal stirring of a passive scalar on the 2D torus by a band-limited flow with an enstrophy budget (MIX-T2-K4)*, `status = "open"`, `checked = "2026-12-15"`, `settled = null`) still presents the proposer's original 7 December 2026 baseline (`#307`) as the active record in `best_known`:

> **`best_known` (current):** `| **Record: adjoint-based L-BFGS optimization of the whole protocol...** | **0.00762911** | 0.188636 |`

and leaves `status = "open"` and `settled` empty despite criterion `(a)` in `statement` explicitly defining a contribution as any admissible 100-slab protocol achieving $M_{\mathrm{pinned}} \le \text{record\_cutoff} = 0.00762148$ (at least $0.1\%$ below `0.00762911`).

In reality, **four accepted community solutions were submitted and accepted *before* the entry's `checked = "2026-12-15"` date** — including **two `Audited`, Grade-A** protocols (`#347` and `#393`, each with separate exact-integer continuum upper bounds) — and a **fifth** accepted solution (`#1676`) lowered the record even further before the 17 December 2026 catalog snapshot:

| Issue | Date | Relation to `checked` (`2026-12-15`) | Status / Grade | Certified $M_{\mathrm{pinned}}$ | Continuum upper bound $M^*$ | Reduction vs. catalog `0.00762911` |
|---|---|---|---|---|---|---|
| `#307` (proposer baseline) | 2026-12-07 | Baseline | Proposal | `0.00762911` | `0.00762911` (float estimate) | `0.00%` (still listed as `**Record**`) |
| **[#347](https://github.com/OpenRSI-Foundation/physics-commons/issues/347)** | 2026-12-08 | **7 days pre-`checked`** | **Audited / Grade A** | **`0.00703489`** | `<= 0.007034886323` | **`-7.79%`** |
| **[#393](https://github.com/OpenRSI-Foundation/physics-commons/issues/393)** | 2026-12-09 | **6 days pre-`checked`** | **Audited / Grade A** | **`0.00663013`** | `<= 0.006630126643` | **`-13.09%`** |
| **[#937](https://github.com/OpenRSI-Foundation/physics-commons/issues/937)** | 2026-12-14 | **1 day pre-`checked`** | AI-checked / Grade B | **`0.00512338`** | `<= 0.005123373250` | **`-32.84%`** |
| **[#958](https://github.com/OpenRSI-Foundation/physics-commons/issues/958)** | 2026-12-14 | **1 day pre-`checked`** | AI-checked / Grade B | **`0.00357304`** | `<= 0.003573069965` | **`-53.17%`** |
| **[#1676](https://github.com/OpenRSI-Foundation/physics-commons/issues/1676)** | 2026-12-16 | Pre-snapshot | AI-checked / Grade B | **`0.00286651`** | `<= 0.002866507582` | **`-62.43%` (`2.66×` lower)** |

Because all five accepted protocols strictly beat `record_cutoff = 0.00762148` — with `#393` (`Audited`, Grade A) and `#1676` both independently re-verified below via exact rational enstrophy certification, the proposer's `check.py`, and an independent 2D pseudospectral IF-RK4 PDE solver — the catalog's `status`, `settled`, and `best_known` record line are substantially out of date.

**Concrete minimal replacement wording**

- Reconcile `status` to `"partially_resolved"` (since criterion `(a)` is repeatedly surpassed while criteria `(b)` proved lower bound $M^* \ge 10^{-4}$ and `(c)` 10% determination remain open), populate `settled`, and update the `best_known` record line:
  > **`settled[0]` (proposed):** *"Accepted community protocols strictly beat the proposer baseline $M_{\mathrm{pinned}} = 0.00762911$ (criterion (a) cutoff $0.00762148$): Audited Grade-A solutions #347 ($0.00703489$, $M^* \le 0.007034886323$) and #393 ($0.00663013$, $M^* \le 0.006630126643$), followed by AI-checked Grade-B improvements #937 ($0.00512338$), #958 ($0.00357304$), and #1676 ($0.00286651$, $M^* \le 0.002866507582$ — a 62.4% reduction below the proposer baseline); criteria (b) and (c) remain open."*
- Retain `#307`'s `0.00762911` row in `best_known` labeled as `"Proposer baseline (2026-12-07)"` rather than `"**Record**"` and update the active record threshold to reflect the accepted progression.

**Unaffected scope**

The mathematical formulation of `MIX-T2-K4`, the open lower-bound and 10%-determination criteria `(b)` and `(c)`, and the individual attribution, grades, and verification statuses of `#347`, `#393`, `#937`, `#958`, and `#1676` are unaffected.

### Evidence and references

#### 1. Independent exact-rational enstrophy and 2D PDE verification (`verify.py`)

- **Official proposer checker (`check.py` from `#307` commit `499cfb5c9d8282c2e0ecb1a679bb8f4900e22e66`) replay:**
  - `#393` (`protocol_393.json`, Audited Grade A): `valid = true`, `slabs_rescaled = 0`, `M_pinned = 0.00663013`, `M_cert = 0.006630125986`, `new_record = true`.
  - `#1676` (`protocol_1676.json`, AI-checked Grade B): `valid = true`, `slabs_rescaled = 0`, `M_pinned = 0.00286651`, `M_cert = 0.002866506957`, `new_record = true`.
- **Standalone independent verifier (`verify.py`, exit code `0`, reading local `catalog_snapshot_entry.json`, `protocol_393.json`, and `protocol_1676.json`):**
  - Verifies in exact `fractions.Fraction` arithmetic that all 100 slabs satisfy $\langle(\Delta \psi_s)^2\rangle \le 1$ with 0 violations (`max_ens = 0.999999996303242` for `#393`; `0.999999996308055` for `#1676`).
  - Runs an independent 2D pseudospectral integrating-factor RK4 advection–diffusion solver ($N = 192$, 2/3 dealiasing, $\kappa = 10^{-3}$, $T = 10$, $\Delta t = 0.01$), obtaining `M = 0.00663030` for `#393` (`-13.09%` vs. `0.00762911`) and `M = 0.00286682` for `#1676` (`-62.42%` / `2.66×` reduction vs. `0.00762911`), agreeing with the certified scores to $< 4 \times 10^{-7}$.

#### 2. Verified primary sources and catalog snapshot

- **Proposal & official checker (`#307`):** https://github.com/OpenRSI-Foundation/physics-commons/issues/307 and `check.py` at https://github.com/xallace/physics-commons-p5/tree/499cfb5c9d8282c2e0ecb1a679bb8f4900e22e66.
- **Accepted Audited Grade-A solutions (pre-`checked`):**
  - `#347` (8 Dec 2026): https://github.com/OpenRSI-Foundation/physics-commons/issues/347 (`Audited`, Grade A, `M_pinned = 0.00703489`).
  - `#393` (9 Dec 2026): https://github.com/OpenRSI-Foundation/physics-commons/issues/393 (`Audited`, Grade A, `M_pinned = 0.00663013`, protocol at https://github.com/misterjac/physics-commons-pc90014/blob/4ff473aa82460cb14c9823b8218b7c759877dfe7/submission/protocol.json).
- **Further accepted solutions:**
  - `#937` (14 Dec 2026): https://github.com/OpenRSI-Foundation/physics-commons/issues/937 (`M_pinned = 0.00512338`).
  - `#958` (14 Dec 2026): https://github.com/OpenRSI-Foundation/physics-commons/issues/958 (`M_pinned = 0.00357304`).
  - `#1676` (16 Dec 2026): https://github.com/OpenRSI-Foundation/physics-commons/issues/1676 (`M_pinned = 0.00286651`, protocol at https://github.com/DelicateNorman/pc-90014/blob/c70021e432a1960e36030672158bc7329557873d/submission/protocol.json).
- **Catalog snapshot audited:** `OpenRSI-Foundation/openrsi-physics` commit `742c28af8d0e150fa3a8535785bf1d32df3d883c`, `data/commons_founding.json` (`no = 90014`) and `data/commons_contributions.json`.

#### Verbatim catalog excerpt

- `no`: `90014`, `status`: `"open"`, `checked`: `"2026-12-15"`, `settled`: `null`
- `statement` (criterion `(a)`): *"(a) a protocol whose pinned numerical score $M_{\mathrm{pinned}}$ (`check.py`, defined under How an answer can be checked) is at most `record_cutoff` $= 0.00762148$, that is, at least 0.1 % below the current record $0.00762911$;"*
- `best_known` (table final row): *"| **Record: adjoint-based L-BFGS optimization of the whole protocol, started from the greedy protocol, perturbed and optimized again** | **0.00762911** | 0.188636 |"*
