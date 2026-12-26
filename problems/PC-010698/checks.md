# Verification notes

Fix a slice. Summing all later Kraus indices collapses the forward norm to that slice. Under the trace all previous sums then collapse by unitality. Starting at the other end gives the identical rank fraction for reverse weights. The event effects agree in trace even for very different pure-state expectations.

For two times, the forward event for a single pair is $P_i U^\dagger Q_j U P_i$ and the backward effect pulled back to the initial frame is $U^\dagger Q_j U P_i U^\dagger Q_j U$. Their equal trace does not require commutativity. This checks the terminal conjugation.

A binary union over the two directions does not require independent endpoint states. For the stronger exponential tail in the proof the power-series remainder is bounded by $(tc)^2/(2(1-|tc|))\le (tc)^2$. Hence the weaker stated constant remains valid after the net argument.

If the event includes every label at some slice then its trace fraction is one and the bound is vacuous, as it must be. Exponential rarity is justified separately for actual macroscopic averages.
