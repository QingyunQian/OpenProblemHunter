# A basin response identity and a sharp kinetic tolerance

Use entropy units with $k_B=1$, at fixed pressure and composition. Fix the metastable ensemble and the basin partition **before** differentiating. For example use inherent-structure labels with a fixed quench rule and a consistent convention for interchangeable particles. Assume temperature-independent integration regions, finite differentiable restricted Gibbs integrals and a single crystal reference. The result applies to any liquid meeting these conditions in the comparison interval. Temperature-dependent reclustering needs moving-boundary terms.

## What changes the ratio

Let $g_i,h_i,s_i,c_i$ be restricted Gibbs free energy, mean enthalpy, entropy and isobaric heat capacity, $w_i\propto e^{-g_i/T}$. Use total quantities throughout or divide the resulting extensive functions by particle number before employing a per-particle Adam–Gibbs constant. Write $A=-\sum w_i\log w_i$, $V=\langle s\rangle-s_x$ for the mean basin entropy relative to crystal, $X=A+V$, and $r=A/X$. Require $A,X>0$. Then $X$ is precisely calorimetric excess entropy with an absolute reference. Define heat responses per unit log temperature
$$D=\mathrm{Var}(h)/T^2,\qquad M=\mathrm{Cov}(h,s)/T,\qquad B=\langle c\rangle-c_x.$$
Since $dw_i/d\log T=w_i(h_i-\langle h\rangle)/T$ and $-\log w_i=h_i/T-s_i+\mathrm{const}$,
$$\dot A=D-M,\quad \dot V=B+M,\quad \dot X=D+B,\qquad
\dot r=\frac{(1-r)D-M-rB}{X}.$$
Dots denote log-temperature derivatives. These formulas include the change of which basins are occupied. Even perfectly harmonic basins with identical heat capacities can have different spectra and hence a nonzero sorting term $M$. Excess heat capacity alone misses this term. Conversely a large $V$ is harmless if $B+M=(V/A)(D-M)$ throughout the window. This is necessary and sufficient for constant ratio.

A soluble contrast uses independent cells with two basins. In each cell set $h_1-h_0=E$, $s_1-s_0=b$ constant, and $s_0-s_x=v$ constant. The upper probability is $p=(1+\exp(E/T-b))^{-1}$, $A$ is binary entropy, $V=v+bp$. Choose $v=-bp(T_*)$. Then $r(T_*)=1$ but $\dot r(T_*)=-b(E/T_*)p(1-p)/A$. Either sign is possible. A small vibrational fraction measured near one temperature, as motivated by neutron and calorimetric work on metallic glasses, alone gives no window guarantee. If the fraction is independently bounded throughout the window it does constrain the error.

## Sharp pass or fail test in decades

Assume the proposed Adam–Gibbs law with constant $C>0$ and known prefactor. Write $y=\log_{10}(\tau/\tau_0)=C/(\ln(10) T A)$. Substituting $X$ with recalibrated constant $C/k$ gives $y_X=y r/k$. Let $u=y r$. To achieve error at most $\delta$ decades at every temperature, the positive fit coefficient $z=1/k$ must lie in every interval
$$[(y-\delta)/u,(y+\delta)/u].$$
Equivalently, on a compact interval with continuous positive data the least possible worst error is
$$\delta_*=\max_{i,j}\frac{|y_i u_j-y_j u_i|}{u_i+u_j}.$$
Here indices range over temperatures. This follows by comparing every lower endpoint to every upper endpoint. Positivity is feasible since upper endpoints are positive. Two temperatures witness any failure. With a free log prefactor, eliminate its offset by requiring the range of $y_i-zu_i$ to be at most $2\delta$, again a set of scalar linear inequalities in $z$. Report the fitting convention.

For calibration at a single temperature $T_*$ use $k=r_*$. A sufficient bound on the error is
$$\frac{\max y}{r_*}\max_T\left|\int_{\log T_*}^{\log T}
\frac{(1-r)D-M-rB}{X}\,d\log T'\right|.$$
One can bound the integrand by envelopes between sample points. For example at $y=15$ a two percent relative drift from the calibration ratio already costs .30 decades. For uncertain inputs take the intersection over the allowed input set as well to certify a robust fit.

Measure $X$ by anchoring to the fusion entropy and integrating the heat-capacity difference. At matched temperatures measure mean intrastate entropy relative to the crystal including residual and anharmonic contributions, or estimate restricted entropies by basin thermodynamic integration. Then use $A=X-V$. The covariance prediction is independently testable by recording enthalpy and entropy **in the same basins** with equilibrium weights. Validate the configurational relaxation law on held-out temperatures before attributing a failed substitution to the ratio. These tests quantify applicability for a specified decomposition; they cannot extract that decomposition from calorimetry alone.

## What even exact calorimetry cannot identify

Take a four-state cell with enthalpies $0,0,E,E$ and unit microstate weights, against a single crystal level at zero. Put $p=(1+e^{E/T})^{-1}$, $H(p)=-p\log p-(1-p)\log(1-p)$. Three fixed partitions of exactly the same partition function $2(1+e^{-E/T})$ give the following results throughout a nonzero window.

* Group by energy. Then $A=H(p)$, $B=M=0$, $D=(E/T)^2p(1-p)$.
* Put one state of each energy into each of two basins. Then $A=\log 2$, $M=D=0$, $B=(E/T)^2p(1-p)$.
* Isolate one excited state. It has weight $p/2$, enthalpy $E$ and zero entropy. The other basin has smaller enthalpy and strictly positive entropy. Consequently $M<0$ and $A=H(p/2)$.

All three have $X=\log2+H(p)$ with exactly the same excess heat capacity. Their configurational ratios can even move in opposite directions as $T$ rises. The first increases and the second decreases. This ambiguity concerns an inference without basin labels. It does not authorize changing a fixed physical quench convention part way through a calculation. It shows why the covariance and intrabasin heat response cannot be supplied by an arbitrarily accurate calorimetric curve alone. No material-specific estimate of those terms is claimed.
