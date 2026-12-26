# The first Taylor coefficient and the first period localize differently

The distinction matters when using an independent definition of softness. A response localized in space can draw weight from many normal modes, including modes overlapping the first acoustic shell. In the three-dimensional test below, strong localization of the **static** response predicts enhanced scattered power after half a period and after a period. It is a poor predictor of where power first appears at infinitesimal time.

## A clock-independent initial test

Let $H$ be the mass-normalized Hessian and $Y$ contain the initial velocities of the transverse waves (sine and cosine, three axes and two transverse polarizations). Subtract translations. Let $P$ remove the entire first wave shell including longitudinal polarizations by an orthogonal projection onto its complement. With initial displacements zero,
$$
 P U(t)=P\,\frac{\sin(\sqrt H t)}{\sqrt H}Y
 =-\frac{t^3}6 PHY+R,\qquad
 \|R\|_F\le\frac{|t|^5}{120}\|H^2 Y\|_F.
$$
The bound follows mode by mode from Taylor's theorem. Thus site powers start with the squared local three-row block of $PHY$ divided by 36 times $t^6$. The formula avoids fitting a sound speed and eliminates all coherent shell mixing. At finite time it also removes some scattered weight, so the convention must be fixed for both groups. With a displacement rather than velocity launch, the same spatial coefficient occurs at order $t^2$ in displacement. In contrast the static Green function uses inverse powers of stiffness. Their correlation requires physical input.

## Reproducible model and independent selection

Take unit masses at independent uniform positions on a periodic cube of volume $N$. Join each to its twelve nearest neighbors, symmetrize by union, and use central springs at their rest lengths with independent log stiffness of mean zero and standard deviation 0.4. This gives an amorphous unstressed harmonic model. The code checks there are exactly three translation modes within tolerance. For each site $i$ find the direction maximizing local displacement in response to a unit force at $i$ with a neutralizing background. It is the top eigenvector of the $3\times3$ block $(H^+)_{ii}$. Select the top $\lfloor0.05N\rfloor$ sites by this compliance, **before** applying the wave test.

For this force the nonzero modes $v_j$ have coefficients $f_j=v_j^tf$ and stiffness $\lambda_j$. Participation is inverse squared normalized weight sum using $|f_j|^2/\lambda_j$ for compliance or $|f_j|^2/\lambda_j^2$ for displacement power. The reported shell overlap averages $\|(1-P)v_j\|^2$ with these weights. It measures mixing in the spectral decomposition, not the coherent projection of the sum. This separates a local response from a single localized eigenmode. Set the clock frequency to the median frequency weighted by total squared overlap with the initial velocities. Propagate exactly by diagonalization.

## Comparison

[Program](verify.py) · [Eight realization rows](trace/check.txt). Power ratios divide the selected-site mean by the all-site mean, or by a control averaging nonselected sites of matching coordination for each selected site. Reported ranges are across samples, with no independent-site error assumption.

* The median fraction of static displacement power at the forced site is 0.53–0.63. The median effective number of displacement modes is 27–35 at 512 sites and 49–59 at 1000. Their weighted first-shell overlap is about 0.16–0.25. For comparison an isotropic direction in the translation-free space would have average overlap $18/(3N-3)$.
* The all-site ratio at the initial coefficient is 0.94–1.15 and the degree-matched ratio is 0.93–1.21 (outward rounded). The direct value at 0.001 periods agrees within 0.003. At one eighth of a period some of the apparent enrichment disappears after degree matching.
* At one period the all-site ratio is 1.81–2.41 and the matched ratio 1.77–2.48. Even the smallest matched half-period ratio exceeds 1.82. The increase over the initial value has the same sign in every sample.

The clock dependence is a testable source of disagreement with an instantaneous interpretation of [period sampling](https://arxiv.org/abs/2401.08918). This is a finite-size result for mechanically defined cores. The density of low-frequency quasi-localized modes in a particle glass, its nonlinear cores and a $k^4$ Rayleigh window are not certified by these networks. Testing the same projection and both clocks within an independently verified Rayleigh regime is still necessary.
