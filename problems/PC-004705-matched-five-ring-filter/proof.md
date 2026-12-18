# Matched five-ring add-drop filters under coupling disorder vs. diagonal frequency offsets and single-ring baseline

**Answer (Partial / Conditional Result).** **Yes conditionally for chiral-symmetry-preserving (inter-ring coupling) disorder** between two matched five-ring iso-response filters: for the same nominal complex drop response at **every frequency**, identical intrinsic loss, and i.i.d. inter-ring coupling errors, the fixed-channel power yield above 95% increases from 6/16 to 16/16. However, as explicitly shown below, when random ring resonance-frequency offsets ($\sigma_\omega \in [0.01, 0.1]$ in units where $g = 0.1$) break chiral symmetry, the topological interface and four-satellite control achieve nearly identical mean carrier power and yield, and a single add-drop ring with the same external ports and intrinsic loss slightly outperforms both five-ring designs on carrier power under coupling and/or resonance disorder. Thus no universal practical superiority over conventional layouts or protection against diagonal disorder is claimed.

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

## Exact coupling-only process averages vs. resonance offsets and single-ring baseline

For each of the 16 equally likely coupling vectors evaluate $g^2/|g+h+\Sigma(h)|^2$. The table gives power fractions rounded down to six decimals.

|Intrinsic decay|Device|Mean|Minimum|Fraction at or above 0.95|
|---|---|---:|---:|---:|
|0|Interface|1|1|16/16|
|0|Control|0.797639|0.423529|6/16|
|0.001|Interface|0.976798|0.975281|16/16|
|0.001|Control|0.782104|0.419330|6/16|

Thus at positive loss under **purely off-diagonal (chiral-symmetry-preserving) coupling disorder**, the mean improves by more than 0.19469 in absolute power fraction.

**Scope qualification — comparison with a single add-drop ring and impact of diagonal resonance offsets:**
1. *Why the four-satellite circuit was used as the iso-response control:* Matching the entire complex transfer spectrum $g/(z+g+\Sigma(z))$ (including its four transmission zeros at $\omega = \pm 3, \pm 4$) between two five-ring filters forces the partial-fraction decomposition into four detuned satellites, whose carrier robustness relies on cancellation between paired detuned satellites ($\Sigma_{C,j}$). By contrast, a **single add-drop ring** with the same external coupling ($g = 0.1$) and intrinsic loss ($h = 0.001$) gives carrier drop power $(0.1/0.101)^2 \approx 0.980296$ nominally, has no inter-ring couplings to perturb, and slightly outperforms both five-ring circuits on carrier power (while lacking the multi-ring out-of-band spectral shaping/zeros of the five-ring designs).
2. *Breaking chiral symmetry with ring resonance-frequency offsets:* When independent Gaussian resonance-frequency offsets $\delta\omega_r \sim \mathcal{N}(0, \sigma_\omega^2)$ ($r = 0,\dots,4$, with $\sigma_\omega \in [0.01, 0.1]$ in units where $g = 0.1$) are included in `check.py` ($N = 4000$ Monte Carlo samples, `freq_only` and `freq_plus_coupling` with $\pm 10\%$ coupling disorder), chiral protection no longer isolates the zero mode from diagonal perturbations—the topological interface and four-satellite control yield nearly identical carrier power and yield under frequency offsets alone, and the single add-drop ring outperforms both five-ring designs across every disorder level (`check_output.txt`):

|Regime|$\sigma_\omega$|Interface mean (yield $\ge 0.95$)|Control mean (yield $\ge 0.95$)|Single ring mean (yield $\ge 0.95$)|
|---|---:|---:|---:|---:|
|Frequency offsets only|0.01|0.9675 (0.906)|0.9676 (0.908)|0.9710 (0.928)|
|Frequency offsets only|0.02|0.9440 (0.620)|0.9443 (0.620)|0.9477 (0.648)|
|Frequency offsets only|0.05|0.8193 (0.271)|0.8203 (0.264)|0.8234 (0.285)|
|Frequency offsets only|0.10|0.6464 (0.131)|0.6469 (0.131)|0.6501 (0.143)|
|Combined $\pm 10\%$ coupling + freq|0.01|0.9672 (0.906)|0.7778 (0.286)|0.9709 (0.930)|
|Combined $\pm 10\%$ coupling + freq|0.10|0.6481 (0.138)|0.5998 (0.112)|0.6521 (0.147)|

Therefore, this submission establishes a **conditional partial result**: exact chiral-index disorder protection for coupling-only perturbations in compact matched five-ring filters, without claiming general robustness to ring-frequency detuning or superiority over a single add-drop ring.
