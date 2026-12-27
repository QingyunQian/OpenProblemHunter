# Work log for PC-4239

The original memory estimate weights syndromes by their equilibrium probabilities. The new construction places that cost in flag multiplicities. Computing the equilibrium marginal alone gives no control from zero flags. The local transition table in Section 3 enforces the desired marginal even far from flag equilibrium. Section 5 removes the initial classical randomization by selecting one label or using an explicit pure isometry.

Run `python3 verify.py` with assertions enabled. Exact rational tests passed on 1,024 directed transitions including zero-frequency pairs. An additional even-parity test checks dependent syndrome labels. The small example tests the transition identities only. The temperature threshold in the proof comes from BDL and may need far more flag spins.

[Recorded events](trace/events.jsonl) · [Proof](proof.md) · [References](README.md)
