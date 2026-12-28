# Initial and one-period scattering at independently selected soft spots in six small 3D packings

The eight random networks below are auxiliary. Static point-force compliance alone is insufficient evidence for a soft core. The new test uses the Hessian of an interacting packing at a local minimum and a separate low-mode criterion.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9875#issuecomment-8114516005) requested a structural model and found participation over about 24–42 modes even at random sites in the original networks.

The distinction matters when using an independent definition of softness. A response localized in space can draw weight from many normal modes, including modes overlapping the first acoustic shell. In the three-dimensional test below, strong localization of the **static** response predicts enhanced scattered power after half a period and after a period. It is a poor predictor of where power first appears at infinitesimal time.

## A clock-independent initial test

Let $H$ be the mass-normalized Hessian and $Y$ contain the initial velocities of the transverse waves (sine and cosine, three axes and two transverse polarizations). Subtract translations. Let $P$ remove the entire first wave shell including longitudinal polarizations by an orthogonal projection onto its complement. With initial displacements zero,
$$
 P U(t)=P\,\frac{\sin(\sqrt H t)}{\sqrt H}Y
 =-\frac{t^3}6 PHY+R,\qquad
 \|R\|_F\le\frac{|t|^5}{120}\|H^2 Y\|_F.
$$
The bound follows mode by mode from Taylor's theorem. Thus site powers start with the squared local three-row block of $PHY$ divided by 36 times $t^6$. The formula avoids fitting a sound speed and eliminates all coherent shell mixing. At finite time it also removes some scattered weight, so the convention must be fixed for both groups. With a displacement rather than velocity launch, the same spatial coefficient occurs at order $t^2$ in displacement. In contrast the static Green function uses inverse powers of stiffness. Their correlation requires physical input.

## Structural glass control

[Program](glass.py) and [output](glass.txt). Quench independent uniform positions at nominal volume fraction .88 in a periodic cube, equal numbers of diameters 1 and 1.4, unit masses. For contact distance $s$ the mean diameter, use $V=(1-r/s)_+^2/2$. L-BFGS relaxes all positions. The bond Hessian is $s^{-2}nn^t+(r/s-1)(I-nn^t)/(rs)$ in contact, including prestress. Maximum residual force components are below $1.2\,10^{-7}$, three translations are at zero within $10^{-8}$ and the smallest positive eigenvalues exceed .0084. These are numerically stable quenches. No claim of a thermodynamic glass transition is needed.

Before constructing an incident wave, take the five smallest participation ratios $1/(N\sum_i |v_{ji}|^4)$ among the 30 lowest positive modes, summing their squared amplitudes at each site. Select the top $\lfloor N/20\rfloor$ sites by that score. The most localized mode in each sample has participation fraction .071–.143 (rounded). This soft-spot proxy neither solves a nonlinear-mode equation nor guarantees a unique core. Use the 12 transverse sine and cosine initial waves at $2\pi/L$ for both $Y$ and the removed span. Define the frequency by the median eigenfrequency weighted by the summed squared overlaps with $Y$. Compare the selected mean power with the nonselected mean at matched diameter, averaging over the actual species mix of selected sites.

|N|seed|initial|one period|median effective modes, selected / other|
|---|---|---|---|---|
|256|7|1.18|4.03|2.08 / 7.11|
|256|8|1.32|5.08|2.54 / 4.59|
|256|9|1.21|3.27|2.55 / 10.30|
|512|7|1.15|3.18|3.51 / 12.34|
|512|8|1.15|3.31|2.57 / 9.75|
|512|9|1.38|3.45|4.87 / 21.76|

For the modal diagnostic normalize $|v_{ji}|^2/\lambda_j^2$ over $j$ for each site $i$, summing force axes. Effective count is inverse squared weight sum. The corresponding weighted overlap with the first transverse shell has selected medians .114–.211 versus .153–.207 in other sites, with either ordering across samples. This comparison gives no evidence for a distinctive many-mode spreading at the selected sites. Since the score itself favors low modes, a one-period enhancement alone cannot identify hybridization. Only one shell per size was tested. A many-shell attenuation law in larger boxes would be required to identify a Rayleigh regime.

## Auxiliary random network

Take unit masses at independent uniform positions on a periodic cube of volume $N$. Join each to its twelve nearest neighbors, symmetrize by union, and use central springs at their rest lengths with independent log stiffness of mean zero and standard deviation 0.4. This gives an amorphous unstressed harmonic model. The code checks there are exactly three translation modes within tolerance. For each site $i$ find the direction maximizing local displacement in response to a unit force at $i$ with a neutralizing background. It is the top eigenvector of the $3\times3$ block $(H^+)_{ii}$. Select the top $\lfloor0.05N\rfloor$ sites by this compliance, **before** applying the wave test.

For this force the nonzero modes $v_j$ have coefficients $f_j=v_j^tf$ and stiffness $\lambda_j$. Participation is inverse squared normalized weight sum using $|f_j|^2/\lambda_j$ for compliance or $|f_j|^2/\lambda_j^2$ for displacement power. The reported shell overlap averages $\|(1-P)v_j\|^2$ with these weights. It measures mixing in the spectral decomposition, not the coherent projection of the sum. This separates a local response from a single localized eigenmode. Set the clock frequency to the median frequency weighted by total squared overlap with the initial velocities. Propagate exactly by diagonalization.

## Comparison

[Program](verify.py) · [Eight realization rows](trace/check.txt). Power ratios divide the selected-site mean by the all-site mean, or by a control averaging nonselected sites of matching coordination for each selected site. Reported ranges are across samples, with no independent-site error assumption.

* The median fraction of static displacement power at the forced site is 0.53–0.63. The median effective number of displacement modes is 27–35 at 512 sites and 49–59 at 1000. Their weighted first-shell overlap is about 0.16–0.25. For comparison an isotropic direction in the translation-free space would have average overlap $18/(3N-3)$.
* The all-site ratio at the initial coefficient is 0.94–1.15 and the degree-matched ratio is 0.93–1.21 (outward rounded). The direct value at 0.001 periods agrees within 0.003. At one eighth of a period some of the apparent enrichment disappears after degree matching.
* At one period the all-site ratio is 1.81–2.41 and the matched ratio 1.77–2.48. Even the smallest matched half-period ratio exceeds 1.82. The increase over the initial value has the same sign in every sample.

The clock dependence is a testable source of disagreement with an instantaneous interpretation of [period sampling](https://arxiv.org/abs/2401.08918). This is a finite-size result for mechanically defined cores. The density of low-frequency quasi-localized modes in a particle glass, its nonlinear cores and a $k^4$ Rayleigh window are not certified by these networks. Testing the same projection and both clocks within an independently verified Rayleigh regime is still necessary.
