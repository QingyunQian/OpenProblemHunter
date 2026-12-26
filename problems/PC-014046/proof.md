# A local-instrument obstruction to exact erasure of a spacelike pointer

## Hypotheses and statement

Consider one update, in the interaction picture relative to the intervening hypersurface evolution. Work with the following operational meaning of a compact collapse and a distant alternative.

* There is a bounded spacetime neighborhood $O$ of the compact collapse patch. A normal completely positive instrument $\mathcal I$ describes the alternatives of this update, including no event if appropriate. In Heisenberg notation $\mathcal I_\Omega$ is unital. It fixes the algebra of the spacelike exterior of $O$ pointwise. It is enough to require this in all normal input states for the exterior observables. This is a localization assumption about the update, stronger than lack of controllable signaling alone.
* Write $M$ for the commutant of the exterior algebra and $N$ for the local factor of a bounded spacelike separated pointer region. Then $N\subset M'$. A distant record is a nonzero projection $P\in N$. A component strictly confined to that record is obtained by filtering the reference state $\omega$ with $P$. More generally allow any local filter $L\in N$ with $P L=L$. Strict removal requires vanishing selected weight from this component, not merely making it very small.
* The reference normal state $\omega$ is faithful on $M\vee N$. For example a vacuum vector cyclic in a third open region spacelike to both patches is separating for $M\vee N$, since that third algebra commutes with both. This is the Reeh–Schlieder input. It is not a claim that every prepared state is separating.

**No-go.** Every event of nonzero reference probability retains strictly positive weight from every such nonzero filtered component. Under a split inclusion there is a uniform positive floor at fixed nonzero marginal probability thresholds. The floor also applies to a measurable choice of which remote record to test based on the continuous collapse outcome. The statement requires neither a preferred frame nor absence of interactions. It applies to an interacting net satisfying these assumptions.

## Fixed events

Let $E_\Delta=\mathcal I_\Delta(I)$. For every exterior operator $B$,
\[
 \mathcal I_\Delta(B)=B E_\Delta=E_\Delta B .
\]
Indeed an exterior unitary $U$ is in the multiplicative domain of the total map. In a Stinespring dilation of the total channel with a flag for $\Delta$ versus its complement one has $(U\otimes I)V=VU$ in the ordinary global Hilbert-space formulation, since expanding the squared difference gives zero. In a general representation replace $U\otimes I$ by $\pi(U)$. The flag commutes with the represented algebra, so the same intertwining identity on both sides gives the displayed formula, extended linearly to all exterior operators. This derives effect localization without a pointwise assumption on individual Kraus operators.

For $F=L^\dagger L$ scale the filter to a contraction. The joint weight from that component is
\[
 \omega(L^\dagger E_\Delta L)=\omega(E_\Delta F)>0
\]
when $E_\Delta,F$ are nonzero. To verify strict positivity, take a nonzero spectral projection of $E_\Delta$ bounded away from zero. It lies in $N'$. Compression of the factor $N$ to that projection is a faithful normal representation, since its kernel is a weakly closed ideal and the representation is nonzero. Thus $E_\Delta F$ is positive nonzero. Apply faithfulness. The conditional event probability divides this weight by $\omega(F)$. Conversely if the two operators commute, a reference-null event stays null after any such filter. The two outcome measures are mutually absolutely continuous.

For a record projection the same joint weight is $\omega(\mathcal I_\Delta(P))$, so this also tests the *post-update* record, without interpreting any decomposition of a mixture. The result covers an orthogonal pair $P,I-P$ with both components present, however uneven their initial weights.

## Split pairs, continuous outcomes and a quantitative version

Assume multiplication identifies $M\bar\otimes N$ normally with $M\vee N$, as for split separated regions with the required buffer. Define the independent normal state $\sigma=\omega_M\otimes\omega_N$. For each $0<r\le1$ put
\[
 c(r)=\min\{\omega(C): 0\le C\le I,\ \sigma(C)\ge r\}.
\]
This is **positive**: the feasible set is ultraweakly compact and both functionals are normal, so a zero minimum contradicts faithfulness. In particular $\omega(E_\Delta)\ge u$ and $\omega(F)\ge v$ imply joint weight at least $c(uv)$, uniformly over all instruments satisfying the hypotheses on the same pair and state. If the reverse relative entropy $D(\sigma\Vert\omega)$ is finite one has explicitly
\[
 c(r)\ge \exp[-(D(\sigma\Vert\omega)+\log 2)/r].
\]
Apply data processing to the binary effect $C$ and use binary entropy at most $\log 2$, in nats. Finiteness of this *reverse* entropy is an extra condition only for the displayed formula.

For a standard outcome space put $\mu(\Delta)=\omega(E_\Delta)$. The POVM defines a normal unital positive, hence completely positive, integration map $J:L^\infty(\mu)\to M$. Faithfulness makes this well defined on equivalence classes. For any measurable family of remote effects represented by $0\le F_\bullet\le1$ in $L^\infty(\mu)\bar\otimes N$, take
\[
 C=(J\bar\otimes\mathrm{id})(F_\bullet).
\]
The independent probability is $\sigma(C)=\int\omega_N(F_z)\,d\mu(z)$. The actual averaged weight is $\omega(C)$, by the fixed-event formula on simple tests and normal extension. Thus a remote branch selected as a function of the flash cannot have zero averaged surviving weight if its independent probability is positive. This step avoids assigning nonzero mass to individual continuum points or intersecting uncountably many almost-sure statements.

## What would evade this argument

It suffices that the three hypotheses hold on one update where the law demands strict removal. Covariance cannot restore a zero that already contradicts the local probabilities. Subsequent tail regeneration is irrelevant. Conversely a particle configuration projector on a hypersurface need not belong to a spacelike local field algebra. A compulsory global stochastic evolution need not fix the exterior when isolated as a single update. A nonfaithful prepared state can also admit exact exclusion. The proof therefore does not settle every relativistic particle-position model with a compact profile. It specifies a no-go regime and a uniform obstruction within that regime.
