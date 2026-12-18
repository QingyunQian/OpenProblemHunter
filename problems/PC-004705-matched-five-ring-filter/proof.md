# Matched five-ring add-drop filters

**Answer.** Yes in a specified coupled-mode process. For the same nominal complex drop response at **every frequency**, identical intrinsic loss and i.i.d. inter-ring coupling errors, the fixed-channel power yield above 95% increases from 6/16 to 16/16. This is an analytical device model, with no claim about a fabricated wafer.

## Physical layout and calibration

Use five single-travelling-mode rings in a selected frequency window, negligible backscatter and no direct bus-to-drop path. A central ring couples to two buses with external amplitude-decay rates $g/2$ each. The four satellite rings couple only as specified below. The drive and drop amplitudes each have coefficient $\sqrt g$. Take $g=1/10$ in a common frequency unit small compared with the free spectral range. Uniform intrinsic amplitude decay is $h=1/1000$. Nominal dimensions are set once, with no individual retuning after fabrication. The metric is drop power at the assigned carrier, detuning zero. The source frequency and external couplers are fixed in both devices.

* Interface device. All rings are resonant. On each side $j$ of the central site place a nearest-neighbor dimer. Hopping from center to near site is 1 and from near to far site is $b_j$, with $b_1=3$ and $b_2=4$. The five-site sequence is $3,1,1,4$.
* Conventional control. Use a central ring and four directly side-coupled satellite rings, two at each pair of detunings $+b_j,-b_j$ (one at each sign for each $j$). All four spoke hoppings are $1/\sqrt2$. These are ordinary independently detuned resonators with no dimerization.

Both circuits have four inter-ring couplers. The independent process variable at each is a multiplicative error $x$ equal to $9/10$ or $11/10$ with equal probability. For example at common exponential evanescent decay length $\ell$ these are offsets $-\ell\log x$ applied to each design gap. Intrinsic frequencies are held at design values. The conclusion is conditional on this process model.

## Transfer and protection

Put $z=h-i\omega$ and solve the passive linear system with matrix $zI+iH+g|0\rangle\langle0|$, where $H$ contains real hoppings and detunings and site zero is central. Up to a fixed phase the drop amplitude is $g/(z+g+\Sigma(z))$. Eliminating each satellite pair by a Schur complement gives the respective contributions, with $(x_j,y_j)$ the two process multipliers of that pair,
$$
\Sigma_{T,j}=\frac{x_j^2 z}{z^2+b_j^2 y_j^2},\qquad
\Sigma_{C,j}=\frac12\left(\frac{x_j^2}{z+i b_j}+\frac{y_j^2}{z-i b_j}\right).
$$
They agree identically for nominal multipliers one. Indeed diagonalizing the two independent dimers implements exactly the nominal change of basis. The physical process acts in the layout basis, so the two random perturbations are different after that change of basis even though the physical error law is the same.

The first design is a finite SSH domain wall. In a common unit-cell convention grouping sites $(-2,-1),(0,1),(2,3),\ldots$, the two extended symbols are $3+e^{ik}$ and $1+4e^{ik}$, with windings zero and one. The truncated chain terminates on complete strong dimers away from the interface. Sublattice symmetry and the index imbalance pin an exact mode with center amplitude one, zero near amplitudes and far amplitudes $-x_j/(b_j y_j)$. This recurrence would decay into either extended bulk under the specified disorder, since all weak/strong ratios are below one. Finite-size pinning itself follows from the bipartite index and needs no bulk approximation. Other bipartite designs can share this mechanism.

At $h=\omega=0$ the interface self-energy vanishes for **every** positive coupling realization. In contrast, each control pair contributes $i(y_j^2-x_j^2)/(2b_j)$, whose accidental cancellation is sensitive to independent errors. With positive loss the interface incurs a small real self-energy bounded by $h\sum_j(1.1/(0.9 b_j))^2$. This explains why the comparison survives loss.

## Exact process averages

For each of the 16 equally likely vectors evaluate $g^2/|g+h+\Sigma(h)|^2$. The table gives power fractions rounded down to six decimals.

|Intrinsic decay|Device|Mean|Minimum|Fraction at or above 0.95|
|---|---|---:|---:|---:|
|0|Interface|1|1|16/16|
|0|Control|0.797639|0.423529|6/16|
|0.001|Interface|0.976798|0.975281|16/16|
|0.001|Control|0.782104|0.419330|6/16|

Thus at positive loss the mean improves by more than 0.19469 in absolute power fraction. The script uses rational real and imaginary parts without sampling. Strict margins on the finite set imply persistence of the yield separation for sufficiently small additional bounded perturbations by continuity. Arbitrarily large diagonal errors break chiral protection, and correlated errors maintaining equal control-pair weights could remove the advantage. This is one matched comparison, with no optimality claim over conventional designs.
