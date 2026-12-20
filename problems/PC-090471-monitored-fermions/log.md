# Record of the calculation

On 20 December 2026 the search began with density fluctuations. Correcting a Fourier density by its current divided by the monitoring rate leaves a drift of order momentum squared. This gives a closed scalar comparison at late times. The entropy estimate uses diagonal leakage weights at every depth of the interval. An initial global use of the entropy–variance comparison gave twice the leading upper coefficient of the position-weighted estimate.

A separate attempt to control absolute matrix elements led to the reference measure. Two copies differing at the terminal sites carry one open disagreement path. Bounding all histories separately loses control exponentially in the volume. Resumming the complement at fixed path restores contraction. Bounding both choices of replica separately suggested the sufficient condition $\gamma>16J$. Keeping the diagonal blocks together and weighting only changes of time direction lowered that sufficient threshold to $4(1+\sqrt2)J$.

[The first research checkpoint](trace/start.txt) records both approaches at 08:56:49 UTC. At 08:57:35–36 UTC [checks.py](checks.py) tested the local maps, disagreement-path tracing and mode weights. At 09:03:44–45 UTC [regroup.py](regroup.py) regenerated contributions by scheduling the marked walk independently. All signed endpoint arrays agreed. The [tool export](trace/development.jsonl) contains the selected development commands, the two stages of the written proof and captured outputs where available. Shell output dates are original. The interface gives durations but no separate per-command wall clock. Machine and working-directory identifiers are masked. This scoped record omits unrelated thread activity. The preceding discovery account is a written summary.

## References and scope

* [Niederegger, Vovk, Starchl and Sieberer](https://arxiv.org/pdf/2510.19459), especially §§I–II and the treatment of cumulants in §IV. The field-theory prediction motivates the question. We use no extrapolation from the predicted crossover.
* [Cao, Tilloy and De Luca](https://arxiv.org/pdf/1804.04638), equations (3), (8), (10), for continuous monitoring of the free chain.
* [Fava, Piroli, Bernard and Nahum](https://arxiv.org/pdf/2407.08045#page=7), §V.A, for the broader rigorous area-law question.
* [Torres Alegre](https://arxiv.org/abs/2607.16278) on number fluctuations and entanglement-spectrum participation, and [Aditya, Chahine and Buchhold](https://arxiv.org/abs/2612.00186) on hydrodynamics of measurement records, consulted for comparison. Neither approximation nor empirical fits enter the proofs.

Qingyun Qian also proposed this problem. The source search, proof development, tests and writing used OpenAI Codex. Computations used remote Linux CPUs.
