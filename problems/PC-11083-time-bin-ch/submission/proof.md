# Exact asymmetric time-bin CH threshold with dephasing and a finite error budget

No-click-inclusive violation with active routing and both reference settings on the rare bin.

In this analyzer family the exact efficiency criterion is $\eta_A^{-1}+\eta_B^{-1}<2+v^2$ at coherence visibility $v$. A finite-amplitude optimizer and an unconditional trial-error allowance follow. Actual spacelike operation with these efficiencies remains open.

## Trial design

Use fixed pump frames chosen before the experiment. Include empty, lost, extra-click and routing-failure frames. A synchronized coherent demultiplexer delays the early rail into overlap with the late rail. Select either one bin directly or a tunable coherent combination, with a binary event for the designated output and zero for all other records including no click. No middle-slot selection. For ideal calculations assume vacuum or a single pair, no false positives and independent setting-independent efficiencies including the router. Bound deviations separately.

The CH score $J=P_{00}+P_{01}+P_{10}-P_{11}-A_0-B_0$ uses joint ones and marginal ones. Substitution of four deterministic bits gives at most zero. A source at the midpoint with stations a distance $L$ from it can choose settings around $L/(2c)$ after source center and finish readout by $3L/(2c)$, with source and choice half-spans below $L/(8c)$ and outcomes after local choices. These windows give strict remote spacelike margins even for the earliest choices. All relevant emissions must lie within the source span and slower routing, reset and readout must fit the slots. Use independent random choices, setting-independent gates and frame separation excluding overlap.

## Optimization

In the $00,11$ subspace use the density matrix proportional to $(1,vr;vr,r^2)$ with $0<r\le1$ and $0<v\le1$. Both reference projectors select 1. Let the other projectors have squared overlaps $a,b$ with bin 0. Opposite phases minimize the subtracted coincidence. Dividing the coincidence combination by $\eta_A\eta_B r^2/(1+r^2)$ gives

$$2-(1+r^{-2})ab+(2v/r)\sqrt{ab(1-a)(1-b)}.$$

At fixed product set $a=b$ by AM-GM. Maximizing the remaining parabola gives $a=vr/(1+r^2+2vr)$ and value $2+v^2/(1+r^2+2vr)$. The normalized singles penalty is $\eta_A^{-1}+\eta_B^{-1}$, proving the strict criterion by taking the supremum as $r$ tends to zero. At zero visibility no violation occurs. The threshold alone can be misleading since the prefactor vanishes.

Under uniform settings use per-frame score $4s_{xy}AB-2[ x=0 ]A-2[ y=0 ]B$ with $s_{11}=-1$ and other signs positive. At fixed settings its range width is at most four. Thus a joint record coupling with mismatch probability $e$ averaged over settings costs at most $4e$. For single-pair probability $p$, other frames ideally vacuum, require $4e<pJ_{\rm pair}$. This accounts for arbitrary multipair records and dark counts if included in the independently bounded mismatch. The check compares direct Born probabilities to the formula and reports a finite budget.

## Sources

[Physics Commons PC-11083](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11083) · [Frozen statement](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/189302807de5630d1e746be837e976127fda4b39/data/commons/p/554.json)

Background abstract — Postselection-loophole-free Bell violation with genuine time-bin entanglement (https://arxiv.org/abs/1804.10150)
