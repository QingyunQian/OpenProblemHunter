# How much unexplained isotope shift can a King-plot force limit tolerate?

## Results

We use the four adjacent isotope differences from 168 to 176 as coordinates. All results are feasibility statements for closed error boxes. They carry **no Gaussian significance**. We give the Standard Model (SM) an arbitrary mass coefficient for each line and **two** free, shared isotope shapes with arbitrary line coefficients, representing the field shift and one effective higher-order term. Further omitted effects are bounded by $E$ Hz **per originally measured isotope pair per line**, in addition to $k$ times each reported uncertainty. All inverse nuclear masses are shared across lines.

* With $k=3$, the least $E$ admitting **zero** force for the 411, 467 and 578 nm lines lies in $(81.248046875,81.25]$ Hz. Adding 361 then 507 nm preserves that bracket. Adding the 431 nm measurements increases it to **$(140.1328125,140.134765625]$ Hz**. No electronic new-force coefficients enter these tests.
* For 411, 467, 578, 361 and 431 nm at 1 eV, use Ishiyama et al. Table S7, TW row. With fixed electronic coefficients and $k=3$, allowing **any** coupling still requires $E$ in excess of 106.62109375 Hz, with 106.625 Hz sufficient. At $E=141$ Hz the signed coupling interval is approximately $[-2.74454\,10^{-11},3.92142\,10^{-13}]$ including zero.
* With $k=3,E=0$ on that same five-line set, widen the electronic coefficients independently by a common relative half-width. The infimum width for an unbounded coupling set lies between **19.3463134765625% and 19.346923828125%**. At 20% the set has three components with two infinite tails. At $E=141$ Hz and 20% the whole real line is feasible. This is a sensitivity experiment. It assigns no probability to the electronic calculations and does not infer that their errors actually vary independently.

The three- and six-line zero-force thresholds and the five-line free-coupling threshold concern distinct datasets. Below, a second electronic calculation supplies a discrete mass scan. We never combine electronic factors from different methods into one fitted vector.

## Exact reduction

Let $y_i$ be the unknown true row in adjacent-pair coordinates after the bounded residual is removed. Write $m_j=1/\eta_j-1/\eta_{j+1}$ with $\eta_A=M_A/M_{172}$ and $h=(-2,-2,-2,-2)$. At a given mass consider
$$
 y_i=K_i m+F_i r+G_i s+q D_i h .
$$
The two real four-vectors $r,s$ are unrestricted. Using the convention of Door et al. Eq. (1), $q=\alpha_{\rm NP}/\alpha_{\rm EM}$ and the signed product reported here is $g=4\pi\alpha_{\rm EM}q=(-1)^{1+s_\phi}y_e y_n/(\hbar c)$. Use $1/\alpha_{\rm EM}\simeq137.035999$ only for decimal display. For Ishiyama's $X_i$ convention replace $D_i$ by $X_i$ and $q$ by $\alpha_{\rm NP}$, so $g=4\pi q$. Absolute values remove the spin sign. Masses are in eV in natural units.

Stack the mass row and all force-subtracted rows. A fit exists **if and only if** the stack has rank at most three. Necessity is immediate. Conversely, extend the nonzero mass vector to a basis of the row space and pad to three vectors if necessary. This constructs the free isotope shapes. Equivalently there is a nonzero four-vector $v$ annihilating every row. Orient it by $h\cdot v\ge0$ and introduce $z=q(h\cdot v)$.

Let $v=(a,b,c,d)$ and let $t_i$ be the coefficients giving $y_i\cdot v$ in the native measurement coordinates for line $i$. The required transformations are

| Wavelength in nm | Pairs in the input | $t_i$ |
|---|---|---|
| 411, 467, 361 | adjacent, lighter minus heavier | $(a,b,c,d)$ |
| 578 | 168–170, 170–174, 172–174, 174–176 | $(a,b,c-b,d)$ |
| 507, 431 | 168, 170, 172, 176 each minus 174 | $(a,b-a,c-b,-d)$ |

For example the missing 170–172 value at 578 nm equals the second observation minus the third. Replacing its uncertainty by an independent error would lose the shared third observation. For inverse masses the coefficients are $u=(a,b-a,c-b,d-c,-d)$. Take reciprocals of the original mass-ratio endpoints in reverse order, with 172 fixed. Demand that the minimum and maximum of the linear functional $u$ on that box straddle zero. This is one common mass condition.

For reported native shifts $Y_{ij}$, their uncertainties $\sigma_{ij}$ and electronic centers $D_i$ with half-widths $\Delta_i$, the remaining conditions in Hz are exactly
$$
 |Y_i\cdot t_i-D_i z|\le\sum_j(k\sigma_{ij}+E)|t_{ij}|+\Delta_i|z|.
$$
Indeed each possible row error contribution fills a closed interval, and the Minkowski sum is the interval with summed radii. Given a feasible direction, choose a single common inverse mass vector by interpolation between its extrema, and choose the row errors independently to cancel each scalar mismatch. The row-rank argument then supplies a fit. This proves sufficiency as well as necessity. For the null impose $z=0$ and take $q=0$. If $h\cdot v=z=0$ for nonzero $v$, the same direction works for every coupling.

## Computation and completeness

Split by the signs of the five coordinates $(v,z)$ and the differences appearing in $u$. Every absolute value and mass endpoint choice is now linear. Each region is a pointed rational polyhedral cone. Start from the five signed coordinate rays, then cut by each homogeneous half-space. For opposite-side rays $p,q$ with $w p>0>w q$, a new ray is proportional to $(w p)q-(w q)p$ when they span a two-face. This is exhaustive by slicing a pointed orthant with its positive signed one-norm equal to one. Cutting the resulting polytope retains surviving vertices and creates new vertices on crossing edges. The default test for a two-face checks absence of a third extreme ray on all common active constraints. The alternative --rank test requires three independent common active normals in five coordinates. All signs, ranks, splits and ratios use integers or exact fractions. Each terminal ray is checked directly in the original uncertainty inequalities.

If a cone has any ray with $h\cdot v>0$, positive-denominator rays yield exactly the interval between the extreme ratios $z/(h\cdot v)$ by convex mixing after normalization. A zero-denominator ray with nonzero $z$ adds a half-infinite tail in its sign direction. A cone with only such zero-denominator rays yields no finite fit. The exceptional zero-zero direction is tested separately. Since the sign of $z$ is fixed in each cone, cancellation of opposite infinities cannot hide such a direction. The measured nonzero electronic coefficients and relative widths below one exclude pure $z$ rays in the scans. Merge overlapping intervals across cones **without filling gaps**. Enlarging a box preserves feasibility and any existing unbounded tail, justifying rational bisection. The code also verifies a separate determinant solution at zero error for all five three-transition cases. Run with --witness to print exact rays for selected endpoints and tails.

## Four-line scan using Door et al. Table XV

Use the 411, 467, 578 and 361 nm rows in this order. Signed $g$ endpoints below are rounded for readability. The script prints the full union for each case. With $k=1,E=0$ and fixed coefficients all five sets are empty.

| Mass | $k=3$, fixed coefficients, $E=0$ | $k=3$, independent 20% coefficients, $E=100$ Hz |
|---|---|---|
| 1 eV | $[-7.342,-5.287]\,10^{-12}$ | $[-3.642,5.215]\,10^{-11}$ |
| 100 eV | $[-7.319,-5.271]\,10^{-12}$ | $[-3.641,5.228]\,10^{-11}$ |
| 10 keV | $[-4.882,-3.533]\,10^{-11}$ | $[-1.987,0.1762]\,10^{-10}$ |
| 1 MeV | $[1.207,1.670]\,10^{-9}$ | all real |
| 100 MeV | $[2.135,2.952]\,10^{-6}$ | all real |

The disconnected sets with $k=3,E=0$ and 20% coefficient uncertainty are particularly important. At 1 eV, for example, the four-line allowed set is approximately $([-2.38145,-0.23331]\cup[1.98657,4.81371])\,10^{-11}$. Quoting only its convex hull would incorrectly admit zero. Neither a one-uncertainty inconsistency nor a three-uncertainty nonzero interval establishes a particle. Omitted SM terms may exceed the chosen budget. We have no independent bound certifying that budget.

## Identifiability limit

With **three** unrestricted isotope shapes in addition to the mass term, the mass row plus three complementary rows span the full four-dimensional isotope space. Every coupling then fits any number of transitions exactly, even with fixed electronic new-force coefficients. Consequently five isotopes alone cannot impose a model-independent coupling limit in that class. Additional transitions help test a restricted rank, while more isotopes or external constraints on the shapes or coefficients are required to escape saturation. This remains a partial physical answer. No control of the complete nuclear polarization or higher-order atomic budget is claimed. These feasibility results use different subsets and assumptions from the published statistical King tests.

## Sources

- [Door et al., Eq. (1), Tables I, X and XV, mass ratios, PTB lines and electronic coefficients](https://arxiv.org/abs/2403.07792)
- [Ono et al., Table II, neutral 578 nm shifts](https://arxiv.org/abs/2110.13544)
- [Figueroa et al., Table I, first four shifts in kHz converted to Hz](https://arxiv.org/abs/2111.01429)
- [Ishiyama et al., Fig. 3d and Table S7, 431 nm measurements and 1 eV electronic factors](https://arxiv.org/abs/2505.04154)
- [Ishiyama et al., Table I, 507 nm shifts and restricted-model caveats](https://arxiv.org/abs/2601.08487v2)
