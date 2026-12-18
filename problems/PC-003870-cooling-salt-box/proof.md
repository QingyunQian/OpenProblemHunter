# A return threshold in a salt-conserving box model

Here is an existence result for the box-model alternative. A cold anomaly communicated to the subtropical source faster than to the northern upper ocean transiently reduces the northward density advantage. Slow salt export in the weak regime can then lock in a collapse. This is an explicit idealization to test the sign of this mechanism, not a calibrated threshold for Earth.

Take equal-volume northern and southern surface boxes. Scale salinity difference $d=S_S-S_N$ into buoyancy units. Opposite virtual salt fluxes and exchange proportional to the difference give
$$d'=F-kd,\qquad k=1\quad(d+u<1),\qquad k=\kappa<1\quad(d+u\ge1).$$
Each box receives half the difference tendency with opposite sign. The exchange coefficient is twice the volume transport per box volume. There is a small residual exchange in the weak state. Here $1-u$ is the thermal sinking head. The source box tracks a prescribed cooling $c$ rapidly, the northern thermal box tracks it with unit time constant $y'=c-y$, and $u=c-y$. For fixed forcing the thermal contrast returns to one. Time is in units of the strong salt exchange time, taken equal to the northern thermal time. This instantaneous convection switch idealizes a sharp loss of deep water formation. The warm end state can have a depleted density margin and residual stratification from previous hosing. We study its return leg.

Use $F<1<F/\kappa$ and the same initial $d_0\ge F$, $u_0\ge0$, $d_0+u_0<1$. Hold freshwater input fixed and cool by $C>0$ linearly in time $T$, then hold. Frozen equilibria $(F,0)$ and $(F/\kappa,0)$ are stable at every forcing. Initially holding the warm forcing would give recovery. On the strong branch during drawdown,
$$d+u=F+(d_0+u_0-F)e^{-t}+(C/T)(1-e^{-t}).$$
After the ramp the excess over $F$ decays. Thus first loss is equivalent to
$$M(T)=F+(d_0+u_0-F)e^{-T}+C(1-e^{-T})/T\ge1.$$
Indeed the ramp expression is monotone and the initial point safe. On the switching surface the weak-side derivative of $d+u$ is $F-\kappa-(1-\kappa)u+c'$. For $F-\kappa>(1-\kappa)(u_0+C)$ it is strictly inward throughout the ramp and hold, so a switch is permanent. The convention takes the weak side at equality. The scalar $M$ is strictly decreasing since $(1-e^{-T})/T=\int_0^1e^{-sT}ds$. There is exactly one finite critical rate $C/T_c$ if $d_0+u_0+C>1$, with $M(T_c)=1$. Otherwise none. Larger initial freshening or thermal lag increases $T_c$, making slower returns dangerous too. With equal thermal response times in the two boxes the forcing contribution to the contrast cancels, leaving exponential relaxation and no collapse for this protocol.

## Variability and robustness

For an initial random margin use the tail probability of $d_0+u_0$ at $F+e^T[1-F-C(1-e^{-T})/T]$ within the initial safe ensemble. For internal salt-flux fluctuations add a zero-mean bounded process $\xi$ to $F$, $|\xi|\le e$, requiring the strict weak-side inequality even for $F-e$. The strong-side sum gains $\int_0^t e^{-(t-s)}\xi(s)ds$. Its first crossing of one decides collapse for every realization. If $\max(M,d_0+u_0)<1-e$ collapse is impossible, and if $M>1+e$ it is certain. These bounds apply without assuming independent kicks and quantify a band of uncertain rates. Holding the final forcing with fluctuations switched off gives the stated frozen equilibria.

Example $F=.8,\kappa=.2,C=.36,u_0=0$. The enclosed bisections bracket the rates for three initial states and two margins. The script also integrates the two prognostic variables with the exchange switch on either side. The box closure, lag sign and scale matching are explicit conditions. Reversing the lag sign makes cooling protective in this example.
