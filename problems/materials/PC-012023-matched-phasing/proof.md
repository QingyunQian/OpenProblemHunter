# Separating missing solid angle from radial coverage

## A completely specified benchmark

Use a synthetic molecular crystal of identical scatterers, one tetrahedral four-atom molecule in a cubic 7.8 Å cell. In units of one fifth of the cell edge the true sites are
$$
 (0,0,0),\quad(0,1,1),\quad(1,0,1),\quad(1,1,0).
$$
This is an idealized homonuclear tetrahedron with edges $1.56\sqrt 2$ Å. Assume kinematic scattering and divide out the known single-atom intensity factor. The observable is
$$
 I_A(h)=\left|\sum_{x\in A} e^{2\pi i h\cdot x/5}\right|^2
 =4+2\sum_{i<j}\cos(2\pi h\cdot(x_i-x_j)/5).
$$
Include one of each Friedel pair with $0<|h|\le R$, using the lexicographically positive integer triple. The axes are fixed. Direct beam excluded. Nonzero multiples of five remain in the list, even though they distinguish no candidates. Repeated grid frequencies are distinct noisy observations.

**Solver.** The known parameters are the cell, grid, atom count and common scatterer. No initial structure, symmetry, shape, bond or distance information is provided. Minimize squared intensity residual over all sets of four distinct grid sites modulo common translation and inversion. Return the structure and the arguments of its calculated structure factors (at nonzeros), up to that ambiguity. Count success only when every minimizing arrangement is equivalent to the truth. An unresolved tie fails. This is a global discrete ab initio phasing method with a strong position grid prior. Its sub-Å resolution setting does not imply sub-Å coordinate search.

For scoring the solver we only need the margin of the true structure against the best competitor. Translate one atom to zero and enumerate $\binom{124}{3}=310124$ triples. Tabulate the sorted six displacement classes modulo sign and periodicity. The checker shows that exactly eight anchored arrangements have the true multiset and that these are exactly its translated and inverted representatives. The remaining 39,710 distinct multisets suffice because the intensity depends only on the multiset. Equal-pattern competitors cannot affect the binary verdict. There is no full-data degeneracy of the target, also checked by its separation in intensity space. This test of success needs no heuristic restart count.

## Mask and noise intervention

For target fractions $0.2,0.5,0.8$ keep the nearest integer number of reflections (round halves up), sorting by $h_z^2/|h|^2$ ascending. This removes two polar caps, one missing cone after Friedel identification. Split ties on the rim in list order. For the spread comparison, on **each exact squared-radius shell** independently select uniformly without replacement the same count as retained by the cone. This controls radial falloff and nominal resolution. A new spread mask is drawn per trial. The cone axis is fixed, so these are conditional rates for that orientation.

For a mask $M$ let $s_M$ be the RMS of the noiseless intensities over $M$. At SNR $q$ observe $I_A+s_M\xi/q$ with independent standard normal $\xi$ per reflection. Both masks get the same standardized noise on shared reflections and the same $q$. The RMS convention prevents a signal-rich mask from gaining higher effective SNR. Assume background-subtracted intensities so negative samples are retained. Repeat with independent standardized noise 240 times, reusing the trial across $q$. The fit uses only the masked observations.

With $D=I_B-I_A$ the competitor's excess residual times $q$ is
$$
 q\sum_M D^2-2s_M\sum_M \xi D.
$$
The minimum must exceed $10^{-8}$ for success. The code checks the gap around that numerical tie convention and monotonicity with $q$ for each realization. All aliases modulo five and inversion are folded *after* sampling for efficient scoring. The loss identity proves equivalence with the full search.

## Successes out of 240, cone / spread

|resolution Å|retained|SNR 0.5|1|2|4|
|---:|---:|---:|---:|---:|---:|
|2.60|12/61|0/0|0/1|0/24|0/147|
|2.60|31/61|1/0|22/31|209/222|240/240|
|2.60|49/61|4/6|95/105|238/240|240/240|
|1.56|51/257|0/3|3/80|111/230|231/240|
|1.56|129/257|21/24|208/204|240/240|240/240|
|1.56|206/257|60/45|228/226|240/240|240/240|
|0.975|211/1054|37/81|225/237|240/240|240/240|
|0.975|527/1054|216/211|240/240|240/240|240/240|
|0.975|843/1054|234/234|240/240|240/240|240/240|

At 1.56 Å, 51 retained and SNR 2, the cone penalty is 49.58 percentage points with paired standard error 3.64 points. At 0.975 Å, 211 retained and SNR 2, it vanishes in this sample. At SNR 0.5 for that latter pair it is 18.33 points (SE 3.73). [All paired standard errors](checks.txt) are the sample standard deviation of the within-trial difference of success indicators divided by $\sqrt{240}$. A zero sample error at saturation does not imply certainty. For a single rate with no failures, the one-sided 95% binomial upper bound on failure probability is $1-0.05^{1/240}$.

There is an exact reason for the first row. All 12 retained reflections have $h_z=0$. Moving the fourth site to $(1,1,2)$ leaves every measured amplitude unchanged while changing the arrangement. No increase in precision can yield a unique answer there. Distributed masks can break the projection degeneracy. At high coverage the angular penalty is small in many settings and need not have one sign. The table estimates recovery under explicit noise and geometry controls. Transfer to real samples would require testing grid mismatch, dynamical scattering, background and detector errors and the particular production phaser. See [MicroED data standards](https://journals.iucr.org/c/issues/2025/07/00/nh3003/) for real missing-cone examples.
