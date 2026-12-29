# A conditional switchback slope with exact WKB variances

## What the comparison establishes

The slopes alone **do not require extra decay of wave energy**. A switchback sample is a moving angular tail. Its filling fraction and the division of power between branches matter. Geometry allows the contrast, without uniquely determining either the conditional exponent or the physical history.

Tenerani et al., §2, average the vector in a sliding window, require an angle greater than $90^\circ$ to this average, and measure the squared component departure **inside** each reversal. Their Table 1 gives radial switchback exponents −3.6 (PSP), −3.8 (Helios) and −3.9 (Ulysses PP94). Large-window unconditional radial exponents are −3.0, −2.7 and −3.3. Thus the question's −4 versus −3 is an approximate contrast. We test its logical content, without treating three slopes as an exact universal fit.

Let $m=|\bar B_r|$ be the magnitude of the running radial mean, orient outward and write $\bar{\mathbf B}=m(\hat r+h\hat n)$, with $\hat n$ the direction of its perpendicular projection. If $|\mathbf B|/m=S$, $\mu$ is its direction cosine relative to the **vector** mean and $\phi$ the azimuth toward the radial direction, the selected moment divided by $m^2$ is
$$
 Q=\mathbb E\left[\left(\frac{S(\mu+h\sqrt{1-\mu^2}\cos\phi)}
 {\sqrt{1+h^2}}-1\right)^2\ \bigg|\ \mu<0\right].
$$
This projection identity allows a different mean in every window. When comparing intervals with varying $m$, average the **product** $m^2Q$ with the original event or time weights. For $m\propto R^{-2}$ the conditional log slope is $-4+d\log Q/d\log R$. The angle cut alone does not imply constant $Q$.

## A prediction from equal transverse magnitudes

Work with $\rho=R/R_0$ and flux-conserving radial mean $m=m_0\rho^{-2}$. Assume constant magnitude within each interval, transverse fluctuation of fixed magnitude regardless of reversal sign, zero transverse mean fluctuation, and unconditioned WKB radial and transverse variances $m^2 v,m^2(d-v)$ with $v=A\rho,\ d=D\rho$, $0<A<D$. Take the transverse fluctuation along a unit direction $\hat t$ perpendicular to both $\hat r$ and $\hat n$, equally in either sense. Constant magnitude then forces the radial field to have equal absolute magnitude on both branches. Its second moment fixes that magnitude. Explicitly,
$$
 \mathbf B/m=J\sqrt{1+v}\,\hat r+\sigma\sqrt{d-v}\,\hat t+h\hat n,\qquad
 \Pr(J=-1)=p=\frac{1-1/\sqrt{1+v}}{2}.
$$
Here $\sigma$ takes both signs equally on each branch. The occupancy $p$ is forced by $\mathbb E B_r=m$ and increases outwards. The constant squared norm is $m^2(1+d+h^2)$. For $h^2<\sqrt{1+v}$ the **actual vector-angle cut** selects exactly $J=-1$ because $\mathbf B\cdot\bar{\mathbf B}/m^2=J\sqrt{1+v}+h^2$. The selected moments are therefore
$$
 D_r=m^2(1+\sqrt{1+v})^2,\qquad D_t=m^2(d-v),\qquad
 \frac{d\log D_r}{d\log R}=-4+1-\frac1{\sqrt{1+v}}=-4+2p .
$$
The last equality predicts a departure from −4 directly from the duty fraction, with no conditional exponent input. For rare reversals $p\simeq v/4$ and $D_r\simeq4m^2$. The unconditional radial power is approximately this latter value times $p$. This calculation accounts for a changing filling fraction while keeping the mean flux and the WKB second moments. Holding the fraction fixed as the wind expands would generally violate those requirements. The angular restriction fails for large enough mean tilt, in which case the initial projection formula is essential.

These states have a sliding-window realization. Use a periodic train of period 30 minutes. In each period give the two transverse signs on the reversed and forward branches fractions $p/2,p/2,(1-p)/2,(1-p)/2$. Every window of integer periods, **at any start phase**, has the specified vector mean. Every contiguous reversal has the same radial squared departure. Time-weighted and event-weighted averages coincide for this realization, including the 30-minute, 3-hour and 8-hour examples of the paper. For an arbitrary chosen window the period can instead be any submultiple. For windows much longer than a period the mean error is bounded by period divided by window length times the maximum departure, by discarding full periods. The classification is stable if the induced dot-product error is smaller than the margin to zero.

The rotations admit a local solenoidal realization as functions only of distance along $\hat n$, since the normal component is constant. In ideal incompressible MHD at each fixed radius one can take velocity equal to magnetic perturbation in velocity units and propagate the sole Elsasser disturbance at the guide-field speed projected on $\hat n$, plus uniform convection. The nonlinear term then vanishes. Jumps are permitted in this traveling profile. Smoothing the angle around the same circle changes bounded moments arbitrarily little as the transition duty tends to zero. Randomizing the transverse direction among radial-mean intervals shares its power between two transverse axes. This supplies admissible local structures. A train at one radius is not asserted to evolve into the next train by an exact solution of the global expanding-wind equations.

## An exact feasibility test and the observed range

For a radial mean in an interval let $X=B_r/m-1$. If $|\mathbf B|/m=S$ is constant, $X$ lies in $[-S-1,S-1]$ and reversal means $X<-1$. Let $p\in(0,1)$ be the **time** fraction, $v$ the total radial variance in units of $m^2$ and $Q$ the selected time second moment in those units. A necessary and sufficient compatibility test is existence of $a$ with
$$
 1<a\le S+1,\quad a^2\le Q\le(S+2)a-(S+1),\qquad
 b=\frac{pa}{1-p}\le S-1,\quad
 b^2\le\frac{v-pQ}{1-p}\le(S-2)b+S-1 .
$$
Require strictness of the first upper moment bound if $a<S+1$. Indeed $a$ is the reversed mean of $-X$, and $b$ is the complementary mean of $X$. For support $[l,u]$ and mean $b$, the extreme second moments are $b^2$ and $(l+u)b-lu$ by Jensen and $(X-l)(X-u)\le0$. Mix a point mass at the mean with the two endpoint masses to attain every intermediate value. For an open lower endpoint use $1+\varepsilon$ on the reversed branch, possible by the specified strictness. Complete each radial value by paired transverse signs at the prescribed magnitude. This proves sufficiency. With event averages one must first restore duration weights, or use the equal-duration realization. The simpler condition $pQ\le v$ alone is often informative.

For a transparent construction through the measured range take $\rho\in[1,5]$, $d=.25\rho$, $v=.04\rho$. The equal-transverse prediction has fitted radial slope −3.956 and transverse slope −3 on a logarithmic grid. To see the remaining freedom let the radial deviation $X$ take $-a$ and $v/a$ with $p=v/(a^2+v)$. Put
$$
 \mathbf B/m=(1+X)\hat r+\sigma\sqrt{1+d-(1+X)^2}\,\hat t+h\hat n .
$$
Then all unconditioned moments above remain unchanged. With $a=1.35\rho^{\delta/2}$, $0\le\delta\le.4$, the square roots are real since $a\le1.35(5)^{.2}<2$ and $2v/a+(v/a)^2<d$. For $0\le h\le.5$ exactly the negative branch passes because $1-a+h^2<0$. Its radial conditional slope is **exactly** $-4+\delta$. The cases $\delta=0,.1,.2,.4$ demonstrate feasibility of −4 and all three quoted slopes. These latter examples impose the desired slope to test compatibility. Only the equal-transverse calculation predicts one without that input. The verifier tests both a radial mean and a perpendicular-to-radial mean ratio rising linearly to .5, with exact time integration of shifted windows.

One should therefore measure occupancy, angular distribution, branch-dependent transverse power and duration weighting alongside the slopes. A departure from $-4+2p$ tests the equal-transverse model under its assumptions. Violation of the moment bounds rules out the broader radial-mean constant-strength model. Neither the conditional slope alone nor this existence demonstration establishes the actual mechanism, excludes nonlinear processes or reproduces the full duration and count distributions.
