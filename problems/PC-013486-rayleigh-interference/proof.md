# A two-source linewidth measurement in the same glass

A quantitative allocation is possible conditional on an independently specified soft subspace and on the experiment defining a contribution. There is generally an interference term. A spectral weight, a location of dissipated response and a causal reduction upon suppressing a source are different questions.

## Fix the intervention before the frequency fit

Use mass-normalized coordinates, removing translations and any rattlers, and the stable Hessian $H$. In a direction and polarization let $f$ denote the non-affine force with the same mechanical normalization as in the full linewidth. Fix a positive frequency window and use the same nonnegative broadening and kinematic factors as in the harmonic mode-sum prescription of the question. The predicted linewidth functional is
$$W(f)=f^*K f,\qquad K=\sum_\nu w(\omega,\sqrt{\lambda_\nu}) e_\nu e_\nu^*,\quad He_\nu=\lambda_\nu e_\nu.$$
Carry out directional averages after forming the separate terms. The method also works for any calibrated positive response kernel. It does not assume damping of a single eigenvector of a finite harmonic sample.

One implementable soft mask uses fixed-radius neighborhoods around all particles. Freeze the exteriors, restrict the quadratic form to displacements supported inside with zero net translation, and retain normalized directions with Rayleigh quotient below a preselected threshold from each local eigensystem. Use their combined span, including entire degenerate subspaces, and orthogonal projection $P$ obtained by singular-value decomposition. Report radius, local threshold, rank and discarded singular-value tolerance. Independent anharmonic core directions can replace this mask. The complement may contain undetected soft motions. No mode is classified by a participation cutoff after hybridization.

## Identifiable data and ambiguity

Set $s=Pf$, $b=(1-P)f$, $A=W(s)$, $B=W(b)$, $C=\mathrm{Re}\,s^*K b$. Compute
$$W(f)=A+B+2C,\qquad W(b+t s)=B+2tC+t^2 A.$$
These are responses to matched generalized strain forces at unchanged Hessian. Measure or compute the full, masked and complementary drives and recover $C$ by subtraction. The signed gain from restoring the local source is $A+2C$; reversing the order assigns it $A$. A symmetric average of marginal gains assigns $A+C$ and $B+C$. Positivity implies $|C|\le\sqrt{AB}$, not that both allocations are positive. If $A+B>0$, $2|C|/(A+B)$ gives an explicit relative tolerance for neglecting interference on that scale. For arbitrary source directions independence holds exactly iff $PK(1-P)=0$ by polarization. For **all** spectral windows separating the distinct frequencies this is equivalent to $[P,H]=0$ by the spectral theorem. For complex drives include a relative phase of $\pi/2$ to recover the imaginary cross term.

A positive partition answering a different question is $\|P K^{1/2}f\|^2$ and $\|(1-P)K^{1/2}f\|^2$. It asks where the spectrally filtered response lies in the chosen decomposition. Also a positive partition is mode intensity times soft participation, made basis independent by using $\sum_\lambda w_\lambda\|P E_\lambda f\|^2$ with whole eigenspace projectors $E_\lambda$. The latter discards coherence between distinct eigenspaces. Neither is generally the gain in the source intervention.

For example let $P$ select the first coordinate and let one hybridized mode $(1,1)/\sqrt2$ carry unit weight, its orthogonal partner zero. Take $f=(1,-2)$. Then $(A,B,C)=(1/2,2,-1)$ and $W=1/2$. Restoring the soft source **decreases** the linewidth by $3/2$ while its filtered response weight is $1/4$. Both modes can have strictly positive frequencies. Hence even perfect total attenuation data cannot supply an interpretation-independent positive split.

## Extracting Rayleigh coefficients

In dimension $d$ divide the three measured terms by $\omega^{d+1}$ using the same convention for half or full widths. Take increasing sizes with many modes per bin before reducing relative bandwidth and frequency. A finite Rayleigh allocation requires separate limits of the scaled Gram entries. The identities and positivity bound pass to those limits. For a finite fitting range use identical positive linear regression weights through zero against $\omega^{d+1}$, which preserves positive semidefiniteness. Total Rayleigh scaling alone does not guarantee separate scaling if large terms cancel. Repeat for matched random masks of equal rank to test enhancement above generic local forcing.

For alternative masks at operator-norm distance $\delta$, $|\Delta A|,|\Delta B|\le2\|K\|\|f\|^2\delta$ by the difference of quadratic forms, and the full-minus-complement gain obeys the same bound. More sharply replace $\sqrt{\|K\|}\|f\|\delta$ by $\|K^{1/2}\Delta P f\|$ in the norm-difference estimate. Mask robustness and small interference must be checked in the actual window. Physically stiffening cores changes $H$ too and is a different intervention.
