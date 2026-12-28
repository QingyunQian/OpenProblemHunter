# Work log for PC-9837

I separated sample complexity from verification runtime. A single hard bit would not spread the distribution. A mixed address selects separate problems, with extra dilution ensuring full support. A uniform-slot reduction handles efficient instances. For worst-case hardness I checked the effect of conditioning on rare accurate bundles via smooth acceptance and marginal relative entropy.

* At conditional acceptance $2/3$, dilution gives $7/12$ and a pair difference $1/(6K)$. At $1/3$ the sign reverses. An adversary can drop whole addresses, but the sign bound charges each one to the full joint TV.
* The test separates $\epsilon/4+\epsilon/8$ from $\epsilon-\epsilon/4-\epsilon/8$. It uses classical outcomes only.
* The probability tilt cannot use the hidden answer. Removing its contribution changes log weight by at most $A/K=o(1)$. The entropy bound controls the hidden marginal, a separate issue from this pointwise estimate.
* The advice length for the worst-case conversion is polynomial for each fixed inverse-polynomial success exponent. One can pre-draw every slot of every trial and overwrite the challenge slot after fixing the advice.

[Recorded events](trace/events.jsonl) · [Proof](proof.md) · [References](README.md)

## Revision of 28 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10733#issuecomment-8137640147). A conditional reduction only. No derivation of the average-case assumption from a standard worst-case separation is supplied.

OpenAI Codex assisted with this revision. The earlier record in this directory describes the original work.
