## Research record

The ordering problem comes from Muciño et al. (2608.26474). I specialize the geometry to diamonds tied to a timelike medium and combine the exact exclusion measure with a channel-level proof that allows joint effects of multiple events.

The model is covariant with a physical timelike velocity field. It does not posit a Lorentz-invariant normalizable distribution of velocities. Collapse labels are latent, and experiments cannot change candidate intensities, smearing or deletion decisions.

The [activity file](trace/activity.jsonl) records selected work on this question, including the manuscript and the results of the checks. GPT-6 in Codex assisted in the research, writing and testing.

### Revision 1
Extended the collapse law from commuting $Z_j$-only collapses to non-commuting event-dependent spin axes $Q_x = \sum_j w_{xj} (\mathbf{n}_x \cdot \boldsymbol{\sigma}_j)$ (with covariant experiment-independent marks $\mathbf{n}_x \in S^2$) plus arbitrary local one-site Hamiltonians $H_j(t)$. Proved that causally ordered collapses genuinely fail to commute ($[Q_x, Q_y] \ne 0$ almost surely) so the covariant ordering changes the joint state, while conditioned on the event set, marks, and noises the ordered evolution still factorizes across sites and preserves exact operational no-signaling for entangled initial states. Added an exact two-qubit Bell-state test in `check.py` verifying non-commutation, nonzero ordering gap, and Alice's reduced-state invariance under Bob's local unitaries and amplitude-damping channel.
