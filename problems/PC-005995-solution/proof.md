# Quartic assignment can reverse the drift in a pinned soft-spin glass

The original frequency changes of about 6% and 4.5% give two-point effective exponents log(barrier ratio)/log(frequency ratio) of about 3.15 and 2.59. The table below and the added controls test a prescribed fourth power. They cannot establish its accuracy beyond that range.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9236#issuecomment-8107191938) reported the quartic reversal and the failed uniform quench, both reproduced here.

**Answer in a finite-dimensional soft-spin glass.** The sign and magnitude of the drift depend on how quartic coefficients are assigned. The stronger statement of a common prefactor across preparations fails detectably. At linear size 7, going from least to most stable increases the accepted mean frequency by about 4.5% and the mean barrier by about 12%. Their fourth-power ratio falls by about 6%. I test the *means* in [the motivating paper, Eq. (9) and Fig. 4](https://arxiv.org/pdf/2610.09619), where the benchmark varied the interaction strength of a fully connected oscillator model. Here only the selection of inherent structures changes at each disorder realization.

## Material and preparation

Take unit-mass scalar particles pinned to a two-dimensional periodic square lattice, one displacement per cell. In dimensionless units


```math
U(x)=\frac12 x^T K x+\sum_i(c_i x_i^4/24-0.14x_i).
```


Nearest-neighbor bonds are independent centered Gaussians of standard deviation .094, symmetrized once. Diagonals are independent uniform on $`[-1.05,-.15]`$, with quartic coefficients 2 for $`K_{ii}<-.60`$ and .5 otherwise. Other entries vanish. Mixed signs, random depths and two species give a frustrated coupled double-well glass. This is a pinned finite-range oscillator glass. It has no translational zero modes. Conclusions concern this model and protocol, without an inference about freely translating structural glasses, a thermodynamic glass transition or an asymptotic exponent.

For each sample, quench ten independent standard normal configurations by BFGS with stationary-point polishing. Choose energy ranks 10, 6 and 1 in ascending order as preparations 0, 1 and 2. This uses energy as a stability measure without using barriers to rank states. Keep the entire Hamiltonian and all random bonds fixed for the three measurements. Use 180 independent landscapes at $`L=5`$ and 120 at $`L=7`$. Exploratory runs tested different quartic choices. These figures use separate seeds from those pilots. All quenched minima have maximum absolute force below $`10^{-9}`$ and smallest Hessian eigenvalue above $`10^{-7}`$.

## Cubic modes, basins and saddle checks

At a selected minimum let $`A=K+\operatorname{diag}(c_i x_i^2/2)`$. For unit $`z`$ set $`y_i=c_i x_i z_i^2`$. Then $`b_2=z^TAz`$, $`b_3=z^Ty`$ and $`b_4=\sum c_i z_i^4`$. Stationarity of the log objective on the sphere is equivalent to $`Az=b_2 y/b_3`$ by homogeneity. The log Hessian at stationarity, times $`b_2/6`$, is


```math
D=A-2(b_2/b_3)\operatorname{diag}(c_i x_i z_i)+(b_2/b_3^2)yy^T.
```


It has a radial null vector $`z`$. Hence positivity of its other eigenvalues checks a strict local minimum. Use all site responses $`A^{-1}e_i`$ as seeds and iterate the normalized $`A^{-1}y`$ up to 80 times. Orient the result so $`b_3<0`$, check the stationarity residual in Euclidean norm below $`10^{-8}`$, and require the second smallest eigenvalue of $`D`$ at least $`10^{-6}`$. Merge overlaps exceeding $`1-10^{-7}`$. Require participation number $`(\sum z_i^4)^{-1}\le5`$. This enumerates verified local minima reached from these seeds without assuming exhaustive coverage.

Select $`8/3<b_3^2/(b_2 b_4)<3`$. The directional expansion is exact because the energy is quartic. Its two positive stationary displacements are


```math
t_\pm=\frac{-3b_3\pm\sqrt{9b_3^2-24b_2 b_4}}{2b_4}.
```


Quench *all* coordinates from $`x+t_+z`$ to $`Y`$, rejecting separation below $`10^{-4}`$. Find a full stationary point $`S`$ starting at $`x+t_-z`$ by solving the gradient equation. Require gradient norm at most $`10^{-8}`$, exactly one negative eigenvalue with both it and all positive eigenvalues at least $`10^{-6}`$ from zero, and energy above both minima.

From $`S\pm\epsilon v_-`$, with $`v_-`$ the normalized negative direction, integrate overdamped descent by explicit steps. Check against $`x,Y`$ in either order, requiring summed endpoint distance below $`10^{-5}`$, and check energy descent at checkpoints every eight steps within $`10^{-11}`$. Use a time budget about 360. Require both $`(\epsilon,\Delta t)=(10^{-4},.25)`$ and $`(5\,10^{-5},.125)`$ to pass. Keep the first verified representative of each distinct new basin per initial state, merging within $`10^{-5}`$. The barrier is $`U(S)-U(x)`$. The one-dimensional maximum is a diagnostic alone.

## Results and uncertainty

Each accepted pair carries one vote, including modes far from the extreme tail. Let $`R=\langle\Delta U\rangle/\langle\omega\rangle^4`$ with $`\omega=\sqrt{b_2}`$. The filter column gives the count passing the derivative and localization cuts. See [the full stage counts](output.txt) for separate stationarity, linkage and deduplication checks.

| $`L`$ | preparation | energy per site | filter | accepted | mean $`\omega`$ | mean $`\Delta U`$ | $`R`$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
|5|0|−.73305|1679|1517|1.24771|1.03243|.42600|
|5|1|−.87225|1716|1595|1.29445|1.14450|.40764|
|5|2|−1.01988|1676|1620|1.32383|1.24408|.40506|
|7|0|−.76939|2288|2076|1.25708|1.05535|.42262|
|7|1|−.86748|2331|2177|1.29390|1.13905|.40639|
|7|2|−.97656|2265|2169|1.31330|1.18182|.39728|

Resample whole landscapes 10,000 times with replacement, preserving the shared disorder and all three preparations, recomputing the pooled means each time. The main contrast is most versus least stable. Pointwise 95% percentile intervals for $`R_2/R_0`$ are

- $`L=5`$ gives .95085 with interval [.91322, .99028].
- $`L=7`$ gives .94006 with interval [.91084, .97084].

Adjacent contrasts need not be resolved. Uncertainty is for this sampling and search protocol. It excludes uncertainty from missed saddles, finite-size extrapolation and model choice. In [check.py](check.py) each comparison prints three successive rows for ratios of mean frequency, mean barrier and $`R`$, each with its two percentile endpoints.

## Quartic controls and exploratory runs

The [research record](trace/activity.jsonl) contains three exploratory L = 5 runs before the final seeds. Uniform quartic (12 landscapes) gave R₀, R₁, R₂ of .5353, .5122, .5227. The reversed assignment (16 landscapes) gave .8796, .9132, .9421. The eventual assignment (32 landscapes) gave .4270, .4071, .3971. The pilot outcomes influenced the model choice, so this is exploratory evidence. The pilots had differing search refinements and are excluded from the estimates below.

[variants.py](variants.py) repeats the final protocol with the same seeds and changes only the quartic coefficients. It drops an entire landscape on a failed quench assertion. This occurred for seed 8634287 in the L = 7 uniform run. Each interval resamples whole retained landscapes with 10,000 paired replicates.

|quartic rule below / above the diagonal cutoff|L = 5, ratio [95% interval]|L = 7, ratio [95% interval]|
|---|---|---|
|2 / .5|.951 [.913,.990]|.940 [.911,.971]|
|1 / 1|.986 [.970,1.002]|.986 [.974,.999]|
|.5 / 2|1.075 [1.055,1.095]|1.042 [1.025,1.059]|

A separate 40-landscape L = 5 check starting at seed 9850200 gives .969, .991 and 1.067 respectively. [Full control output](variants.txt) includes the failure and retained counts. The direction can reverse even with the same quench and saddle search rules.

## Why the ratio can drift

Rescaling displacement by $`\sqrt{b_2/b_4}`$ expresses the entire directional barrier as $`\omega^4/b_4`$ times a function of the derivative ratio. Even excellent agreement of individual multidimensional barriers with this form would leave a shape factor and a weighted prefactor in the means. Exactly,


```math
R=\frac{\langle\omega^4\rangle}{\langle\omega\rangle^4}
\frac{\langle\Delta U\rangle}{\langle\omega^4\rangle}.
```


At size 7 these factors move from 1.22932 to 1.19815 and from .34378 to .33158. The mean saddle barrier divided by the mean directional barrier stays between .9991 and 1 there. Changes in the distribution of modes thus matter even when the mean transverse correction is tiny. For example, the share with $`b_4>1`$ rises from .5795 to .6270. Within that restricted group $`R_2/R_0=.99987`$ with interval [.99129, 1.00829] at size 7 and 1.01037 with interval [1.00053, 1.02017] at size 5. This is a composition diagnostic, without claiming a unique causal explanation. Neither imposing an exact fourth-power law nor fitting a new universal exponent to three nearby means would capture these distinctions.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
