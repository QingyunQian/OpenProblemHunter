# Work record and sources

The source problem leaves the model and statistic open. We sought an ensemble in which the distinct-state contribution to a connected trace statistic survives a double limit. A preliminary parametric construction used a diagonal random action interaction to select equal occupations. For an ordinary form factor the useful modification was to project the random kernel onto its reversal-even part. Pair counts then retain precisely the information needed to distinguish reversal orbits. A weak odd coupling resolves those orbits at time $D/N$.

The first checkpoint in [trace/start.txt](trace/start.txt) records the conjectured crossover on 20 December 2026 at 09:10:33 UTC. The finite checks at 09:11:39–41 UTC covered exact orbit keys and the phase reduction. The fluctuation calculation separated sampling noise from fluctuations of random simplex weights. At fixed mode count this central limit argument is inappropriate, so we used cancellation along an occupation line instead. [Development export](trace/development.jsonl) contains selected commands for the research checkpoint, code, computation and proof. Timestamps within the captured outputs are original. The interface returns durations but no separate wall times for each command. Host identifiers and unrelated activity are omitted.

The numerical columns in [check_output.txt](check_output.txt) are not estimates for a finite-size full ensemble trace. They test the **reduced** occupation characteristic function. The Monte Carlo standard error quantifies sampling fluctuations around a finite-size mean. Finite-size bias relative to the limiting formula is separate. For example, at 30 particles and 121 modes the discrepancy exceeds three standard errors. No extrapolation from these checks enters the proof.

The occupation second moment used as a diagnostic is $\mathbb E |F_1|^2=N(N+M)/(M+1)$. Indeed for the uniform-simplex sampler, $\mathbb E|\mu|^2=1/(M+1)$ by the simplex second moments, and conditioning gives $N+N(N-1)\mathbb E|\mu|^2$.

## References consulted

* [Semiclassical roots of universality in many-body quantum chaos](https://arxiv.org/pdf/2205.02867#page=48), §1.2 and the final discussion of different orders of limits. The paper also discusses a broader question about chaotic rays.
* [Kuipers and Sieber](https://arxiv.org/abs/nlin/0608008) for parametric spectral correlations.
* [Roy, Mishra and Prosen](https://arxiv.org/abs/2203.05439) on form factors in a kicked boson chain with hopping.
* [Fritzsch and Kieler](https://arxiv.org/abs/2302.09955) on coupled chaotic subsystems in random-matrix ensembles.

The proofs are self-contained. OpenAI Codex assisted with the search, construction, proofs, code and writing. All numerical work ran on a remote Linux CPU.
