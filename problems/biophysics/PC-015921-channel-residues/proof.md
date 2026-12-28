# Which gate kinetics survive population averaging? An exact small-signal reduction and a channel-level error test

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Regime, observable and circuit

Predict the amplitude **and phase** of oscillations of mean membrane voltage by cell type near a stable rest. The drive is a small applied AC current. The reduction below holds at first order for any population sizes. It does not assume that synapses, activation or inactivation are instantaneous. It concerns forced oscillations, not spontaneous spiking statistics.

Index cell types by $a$. For a member $i$ of that type write
$$
 C_a\dot V_i=I_i-\sum_j I_{aj}(V_i,x_i)+
 \sum_b\sum_{k\in b} W_{ik}S_k(E_b-V_i),
$$
$$
 \tau_{al}(V_i)\dot x_{il}=x_{\infty,al}(V_i)-x_{il},
 \qquad T_a\dot S_i=S_{\infty,a}(V_i)-S_i .
$$
$W$ is conductance, so inhibition can enter through the reversal potential. Each $ab$ block has row sum $G_{ab}$ and column sum $N_aG_{ab}/N_b$. All-to-all coupling with weight $G_{ab}/N_b$ suffices. Hold a type-homogeneous rest $V_a^0$ by DC bias. Assume positive times and capacitances, smooth currents and a Hurwitz full linearization. Small periodic forcing then has a nearby periodic solution by the implicit function theorem for the period map. The first harmonic below has error $O(\varepsilon^2)$ in voltage at drive amplitude $\varepsilon$ (conservative bound for fixed frequency).

## Reduction and what it discards

Take all derivatives at rest, writing $I_a^{\rm ion}=\sum_j I_{aj}$. Define
$$
 g_a=\partial_V I_a^{\rm ion}+\sum_bG_{ab}S^0_b,\quad
 r_{al}=(\partial_{x_l}I_a^{\rm ion})x_{\infty,al}',\quad
 B_{ab}=G_{ab}(E_b-V_a^0)S_{\infty,b}'.
$$
For complex frequency $z$ let
$$
 Y_a(z)=C_a z+g_a+\sum_l\frac{r_{al}}{1+z\tau_{al}^0},
 \qquad H(z)=\left[\operatorname{diag}Y_a(z)-B
 \operatorname{diag}\{(1+zT_b)^{-1}\}\right]^{-1}.
$$
Then the mean voltage vector is $H(z)$ times the vector of mean current amplitudes. To prove it, linearize the gates. Derivatives of the time constants multiply the zero resting velocity, so they drop out. Average the linear equations within type. Column balance converts the sum of presynaptic perturbations exactly to the presynaptic mean and row balance makes the postsynaptic shunt constant. Eliminating the mean gates and synapses gives the formula. Within-type drive fluctuations of zero mean vanish from these observables to first order, even for nonsynchronous individual responses. Without balance, the projected system need not close.

With capacitances, synaptic transfer and rest held fixed, measurements of **all** entries of $H$ on a frequency interval determine the diagonal rational admittances by inversion and continuation. Consequently the complete ionic information needed in this experiment consists of $g_a$ and the **summed** $r$ for each distinct relaxation time, discarding zero sums. Partial fraction uniqueness proves necessity as well as sufficiency. Individual gates with the same time constant are not resolved. Time constants with zero residue, the voltage derivative of a gate time, and the assignment of equal-pole residues to molecular species are not identified. DC alone retains only $g_a+\sum_l r_{al}$, so pure kinetic changes at fixed steady activation are invisible there. None of these equivalences licenses changing the rest.

## Test for a specified readout

Changing one time at fixed $r$ from $\tau$ to $\tau'$ adds
$$
 b=r[(1+z\tau')^{-1}-(1+z\tau)^{-1}]
$$
to one diagonal entry of the inverse transfer. For scalar measurement $l^*Hf$, the exact linear response change is
$$
 -\frac{b(l^*He_a)(e_a^THf)}{1+bH_{aa}}.
$$
This follows by multiplying out the rank-one inverse. Thus a measurable kinetic effect requires both excitation and visibility. For multiple changes of admittance $\Delta$, if $\|H\Delta\|<1$ then
$$
 \|H_{\rm new}-H\|\le\frac{\|H\Delta\|\|H\|}{1-\|H\Delta\|}.
$$
For a gate made instantaneous one may bound its omitted term by $|r|\,|\omega|\tau/\sqrt{1+\omega^2\tau^2}$ on $z=i\omega$. This supplies a frequency- and circuit-dependent error budget. Even small isolated-channel errors can matter near a collective resonance.

## Two-type test

Use the classical Hodgkin–Huxley gate rates in the absolute-voltage convention (explicit in [verify.py](verify.py)), sodium $m^3h$, potassium $n^4$, leak, reversals $50,-77,-54.4$ mV and capacitance one in conventional units. In E use conductances $(120,36,.3)$ and ordinary rate times. In I use $(100,45,.3)$ and multiply both forward and reverse gate rates by 1.5. These I values and the following synaptic settings are illustrative choices. Both types rest at $-65$ mV. Set $S_\infty(V)=1/(1+\exp(-(V+55)/5))$, $T=(3,7)$ ms, synaptic reversals $(0,-80)$ mV and
$$
 G=\begin{pmatrix}.032&.070\\.040&.055\end{pmatrix}.
$$
All-to-all blocks include self terms. In this case the transverse modes have the single-cell voltage and gate block with synaptic perturbations of zero type mean dropping from the input, plus stable synaptic decay. Rightmost real parts of the collective, E and I voltage-gate blocks are $-.12072,-.12065,-.17934$ per ms. The slower synaptic transverse decay rates are also negative. The residual weights in $(m,h,n)$ order in E are $(-.43156,.07158,.84895)$ with times $(.23677,8.51601,5.45858)$ ms. The code tests the full mean Jacobian against the reduced inverse for each individual 25% slowing.

For E drive at 60 Hz the baseline complex responses are $2.34152-.47056i$ in E and $.06792-.08177i$ in I. Relative changes measure the modulus of the **complex difference** divided by the original modulus.

|gate slowed 25%|E response change|I response change|
|---|---:|---:|
|E sodium activation|2.256%|2.256%|
|E sodium inactivation|.990%|.990%|
|E potassium|18.089%|18.089%|
|I potassium|.0127%|15.256%|

Pure I potassium kinetics are almost invisible in the E measurement despite a substantial I response. E potassium's effect on E falls to 5.01% at 8 Hz and 2.93% at 160 Hz. All pure time changes vanish at DC. Independently integrating the nonlinear synchronous equations and extracting the last three periods gives maximum complex response errors per unit drive of $1.74\,10^{-5}$ and $4.35\,10^{-6}$ at amplitudes .01 and .005. The [record](checks.md) includes both cell types and every gate.

These are subthreshold predictions. Spike thresholds, unbalanced fields, channel noise, or nonlinear synchronization can reveal additional features. No claim about those regimes follows from the inversion.
