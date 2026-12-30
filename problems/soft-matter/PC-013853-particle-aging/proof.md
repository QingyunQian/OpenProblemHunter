# PC-13853 · Phase cancellation and particle accounting during early cyclic conditioning

**Partial result.** I withdraw the post-memory interpretation. Neither a symmetric preparation within each phase nor a joint late change in width and overshoot has been established. Both cycle 4 to 32 intervals include zero.

The 144-box rerun adds a parity-oriented contrast with box-level uncertainty to the earlier stress-variance and startup decompositions. This directly tests the cancellation identified in review.

## Setup and controls

The question concerns a particle mechanism. Edera et al., [Phys. Rev. X **15**, 011043](https://journals.aps.org/prx/pdf/10.1103/PhysRevX.15.011043), Secs. II D, III D, IV B–C and Fig. 5, report narrowing and a growing startup peak and propose erosion of the tails. Chen et al., [Phys. Rev. Materials **9**, 025601](https://arxiv.org/abs/2312.17696), observe decreasing irreversible displacements during training by scattering and rheometry. Here the additional observables are the same particles' nonaffine motion, contact lists, changes in local stress and participation in a subsequent independent startup from each trained state.

I use a three-dimensional athermal glass of frictionless, deformable spheres under periodic simple shear. There are 144 independent initial boxes of 128 particles at volume fraction 0.84. Radii are uniform on $[0.4,0.6)$ in mean-diameter units, positions are initially independent uniform, and the random generator is MT19937-64 with seed $9273121+1777b$ for box $b=0,\ldots,143$. Each overlapping pair gives a repulsion

$$
\mathbf f_{ij}=(R_i+R_j-r_{ij})_+^{3/2}\,\hat{\mathbf r}_{ij},
\qquad s_i=-\frac{N}{2V}\sum_j r_{ij,y} f_{ij,x}.
$$

The factor of two shares a bond equally. Positive imposed shear gives a positive loading stress in this sign convention. The macroscopic shear stress is the mean of the $s_i$. With $H_g=I+g\,\mathbf e_x\mathbf e_y^T$, particle positions are $H_g X_i$ in the sheared periodic cell. Integrate $\dot X_i=H_g^{-1}\sum_j\mathbf f_{ij}$ by forward Euler with step 0.16, i.e. linear drag relative to the affine velocity with mobility one. For stress feedback use $\dot g=\operatorname{clip}[3(\sigma_{\rm target}-\bar s),-0.02,0.02]$. These are reduced units. This deliberately specifies a separate finite glass model. The cited paper used larger boxes with elastohydrodynamic lubrication and a strain-controlled numerical training run. The present protocol uses the two-stage stress driving motivated by their experimental protocol.

Relax for 2,000 steps at fixed cell, preshear every box at **positive** rate 0.001 for 6,000 steps, then switch to zero target stress for 1,000 steps. The preshear flow stress averaged over the last 3,000 steps is 0.00516 [0.00508, 0.00525]. Use two sinusoidal conditioning cycles with target amplitude 0.010 and then 32 at 0.005, each of period 1,600 steps. Here “near yield” uses the low-rate flow stress scale. The large-strain readouts below also lie near 0.005. No zero-rate extrapolation is used. The two stages' initial half-cycle signs are independently balanced, 36 boxes per pair of signs. This phase randomization is part of the preparation protocol.

After each integer cycle, make a copy for a 600-step zero-target recovery. All measurements use that copy. Its further evolution never feeds back into training. Another 600-step zero-target hold is a recovery check. From the recovered states at cycles $c=0,1,2,4,8,16,32$, shear separate copies at rates $\pm0.0008$. Here $c=0$ is before both conditioning and training. Multiplying stress by the loading sign puts both startup curves on the same scale. For the first 48 bins the strain is $0.0064k$, $k=1,\dots,48$. For $c=1,2,32$ continue the test through strain 0.9984.

Intervals in this report are 95% percentile intervals from 4,096 resamples of whole independent boxes with replacement within the four sign groups. Both startup directions, all particle labels and all times from a given box stay together. Peak searches are repeated in each resample. The intervals quantify between-box uncertainty for this model and protocol.

## Pooled diagnostic

The original directional test pools training phases for each startup direction. Let $D$ be the forward minus sign-corrected reverse ensemble curve over all 48 bins, and $P$ the peak of their mean. Estimate the noise scale by resampling the *paired* difference, subtracting the observed $D$ from each replicate. Test $\operatorname{rms}(D)$ against these centered norms. For a scale of the possible remaining asymmetry, add the 95th percentile of the centered norms to the observed norm and divide by the observed $P$ (triangle inequality with a bootstrap error radius).

| Cycle | RMS gap / peak | Error-radius upper estimate | Centered test $p$ | Signed peak gap / peak, 95% interval |
|---|---:|---:|---:|---:|
| 0 | 6.29% | 9.35% | 0.00024 | [2.69%, 11.66%] |
| 1 | 0.92% | 3.86% | 0.894 | [−3.22%, 4.77%] |
| 2 | 0.82% | 3.60% | 0.916 | [−3.62%, 4.32%] |
| 32 | 0.57% | 3.40% | 0.976 | [−3.36%, 4.35%] |

At each measured training age from 1 onward the upper estimate is under 4% and the absolute observed gap in peak heights is under 1% of $P$. The stress distribution's skewness is −0.030 [−0.074, 0.015] at cycle 1 and −0.005 [−0.051, 0.039] at 32. Mean absolute residual macroscopic stress is about $3\times10^{-5}$ at 1 and $2\times10^{-5}$ at 32. The further mean recovered strain over the extra hold is −0.00005 [−0.00113, 0.00099] at 1 and −0.00064 [−0.00135, 0.00004] at 32. Mean **absolute** further drift in individual boxes is 0.00508 and 0.00388 respectively, versus half-range training strains 0.110 and 0.087. Doubling the hold gives a similar decrease in stress variance.

## Why pooling fails

For box b let \(d_b\) be its sign-corrected direction difference averaged over 48 bins. The original statistic uses a phase-pooled curve. Instead calculate \(\langle(-1)^b d_b\rangle/P\), with the original sample's peak fixed as the scale for this additional diagnostic. The parity is the training-phase sign up to convention. At cycle 32 even and odd means in units of P are −0.02938 and +0.03237. Their pooled average is about 0.0015, yet the oriented contrast is −0.03088. At cycles 2, 4, 8, 16 and 32 the pointwise 95% box-bootstrap intervals are respectively [−0.0590,−0.0199], [−0.0617,−0.0191], [−0.0535,−0.0110], [−0.0500,−0.0088] and [−0.0509,−0.0095]. At cycle 1 this particular interval includes zero. Even a vanishing signed average would not establish symmetry of the curve. By Cauchy–Schwarz the absolute mean is only a lower bound for the oriented curve RMS. The review's roughly 4–6% oriented RMS is consistent with cancellation.

I therefore withdraw the proposed memory-loss time. The endpoints 1 and 32 below define an early-transient-inclusive contrast, without any memory-loss criterion. The particle identities are additive across both phases and do not depend on directional symmetry.

## Particle accounting

For consecutive recovered copies define

$$
d_{ic}=\left\|H_{g_c}(X_{ic}-X_{i,c-1})\right\|,
\quad A_{ic}=\mathbf 1\{d_{ic}\ge0.06,\ C_{ic}\ne C_{i,c-1}\},
$$

where $X$ is unwrapped and $C$ contains all labels in positive overlap. The subtracted position is precisely where the previous particle would have gone under the affine change of cell. Thus the observable sees persistent nonaffine displacements and neighbor exchanges. It misses excursions that return perfectly within a cycle. A changed contact need not imply a plastic instability. Requiring a displacement as well separates substantial motion from tiny changes across the contact cutoff.

Let $q_{ic}=s_{ic}-\bar s_c$ with each box centered separately. The pooled within-box variance is $M_c=\langle q_{ic}^2\rangle$. Put $\delta q=q_{ic}-q_{i,c-1}$ and $z=q_{ic}^2-q_{i,c-1}^2$. Then

$$
 M_c-M_{c-1} = 2\langle q_{i,c-1}\delta q\rangle+
                 \langle(\delta q)^2\rangle
              =\langle A_{ic}z\rangle+\langle(1-A_{ic})z\rangle.
$$

The first expression shows why a high rate of rearrangements can coexist with little net aging. At cycle 2 the two terms, in units of $10^{-6}$, are −16.104 and +15.896. At cycle 3 they are −12.632 and +11.594. Local stress release competes with the creation of fluctuations. The second expression partitions the actual net effect, including both directions of transfer.

| Cycle ending | Fraction changing contacts | RMS $d$ | Fraction with $A=1$ | $10^6\Delta M$ |
|---|---:|---:|---:|---:|
| 2 | 0.56765 | 0.08053 | 0.28429 | −0.20778 |
| 3 | 0.43034 | 0.06753 | 0.19575 | −1.03773 |
| 4 | 0.30512 | 0.04711 | 0.10232 | −0.02575 |
| 8 | 0.10498 | 0.02697 | 0.03380 | −0.04494 |
| 32 | 0.00694 | 0.00560 | 0.00136 | +0.00993 |

Between cycles 1 and 32 the stress width drops from 0.00700 to 0.00686. Summing the above identity over 31 transitions gives $10^6\Delta M=-1.931$ [−3.268, −0.668], or −1.831 [−3.137, −0.566] for twice the recovery time.

| Particle-step type | Frequency | RMS $\delta q$ | $10^6$ times contribution to $\Delta M$ |
|---|---:|---:|---:|
| Large displacement and contact change | 2.81% | 0.00536 | −1.521 [−2.516, −0.545] |
| Smaller displacement with contact change | 4.83% | 0.00288 | −0.391 [−1.090, 0.320] |
| Same contacts | 92.36% | 0.00069 | −0.019 [−0.676, 0.627] |

For a regression-to-the-mean check, use $F(q)=(q^2-0.0105^2)_+$, with the fixed cutoff close to 1.5 times the initial width. Count both exits from and entries into the tails, and sum **all** $\Delta F$, including changes within the tails. There are 0.184 exits and 0.178 entries per particle over this interval. Gross losses and gains in $10^6F$ per particle are 20.053 and 19.045. The net is −1.008 [−1.833, −0.224]. Large contact-changing steps contribute −0.863 [−1.468, −0.269] of this net. Thus the tail loss is real but accounts for only about half of the variance change. Measuring only relaxation of particles initially in the tails would substantially exaggerate the effect.

## How the same labels change the overshoot

A one-time stress histogram alone does not determine the nonlinear startup response. The needed extra statistic is the **joint** distribution of training activity and the sign-corrected stress subsequently borne during startup. For label $i$ let $r_{ic}(k)$ be half the difference of its signed forward and reverse startup stresses at the same magnitude of strain. Let $k_c$ maximize $\langle r_{ic}(k)\rangle$ in bins 1–38 (through strain 0.2432). With $\ell_{ic}$ the two-direction sign-corrected mean over 72 further bins from 0.544 to 0.9984, define

$$
 h_{ic}=r_{ic}(k_c)-\ell_{ic},\quad H_c=\langle h_{ic}\rangle,
 \quad m_i=\sum_{c=2}^{32}A_{ic}.
$$

For any collection $G$ of event counts, its contribution is exactly

$$
 \Delta H_G=\Pr(m_i\in G)\,E[h_{i,32}-h_{i,1}\mid m_i\in G].
$$

All classes use the same ensemble peak at a given age. Maximizing separately per particle would break additivity. Thus this is a decomposition of the **change in the macroscopic overshoot**, including the peak shift. The peak strains change from 0.1984 to 0.1792. In units of $10^{-3}$ the peak rises by 0.266 [0.118, 0.414], and $H$ rises from 0.600 to 0.905, a change of 0.304 [0.150, 0.456].

| Mobile contact-changing steps | Label share | $10^6\Delta M_G$ | $10^3\Delta H_G$ (95% interval) |
|---|---:|---:|---:|
| None | 50.35% | +0.141 | −0.0001 [−0.091, +0.094] |
| One | 28.23% | −1.246 | +0.137 [0.069, 0.206] |
| Two or more | 21.41% | −0.826 | +0.167 [0.085, 0.250] |

Here $\Delta M_G$ follows each class through **all** its steps, including the quiet ones, which distinguishes this table from the particle-step decomposition. The labels with at least one event contribute 0.305 [0.183, 0.427] to $10^3\Delta H$. Using 0.04 and 0.08 for the displacement cutoff yields 0.307 and 0.236, respectively. At fixed strain 0.192 the total excess over the flow reference still rises by 0.293 [0.143, 0.448]. With a later starting state, cycles 2 to 32 give $10^6\Delta M=-1.723$ [−2.846, −0.588] and $10^3\Delta H=+0.210$ [0.090, 0.330].

For a stricter comparison, rank the particles in each box by initial $|q|$, partition into consecutive octets and replace the indicator of at least one event by its value minus the octet's event fraction. The corresponding contribution measures excess over random assignment preserving the event count within each octet. For $10^3\Delta H$ this excess is +0.066 [0.019, 0.110]. For $10^6\Delta M$ it is −0.156 [−0.487, 0.168]. Repeating the matching on individual steps within each box and cycle gives a variance excess of −0.298 [−0.852, 0.231]. The matched evidence therefore supports additional information about future overshoot from training mobility. It does not resolve a separate causal effect of mobility on the width beyond initial stress and shared box history.

### Interpretation and limits

The rate of nonaffine contact rearrangements falls steeply during the transient. Release and replenishment of local stresses almost cancel. The small imbalance on rearranging steps accounts for most of the narrowing, and the labels participating in those steps later support an increased excess startup load. Both facts are measured on the same labels. They need no hypothesis that overshoot is a universal function of one variance.

The flow reference matters. The last eight bins of the short startup trace span only 0.2624–0.3072 and can still be in the transient. Using them gives a smaller contrast change of 0.101 [−0.074, 0.264] in the same $10^{-3}$ units. The extended readouts provide three blocks of 24 points at much larger strains. The means after cycles 1 and 32 are respectively (4.96, 4.86, 4.92) and (4.83, 4.93, 4.86) in these units. The reported excess uses all three blocks. It is a finite-strain measure.

Most of the aging in these small boxes occurs early. From cycle 4 to 32 alone, intervals for both variance change and peak shift include zero. Some steps broaden the distribution. This simulation does not determine a long-time logarithmic law, an infinite-volume limit or the numerical effect size in the original solvent model. It resolves the particle accounting in a specified near-flow-stress glass with a phase-pooled readout.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-013853/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14272#issuecomment-8211027546) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/caf6b8001f8da31de43fc2c36e8895ff9fc26494/problems/soft-matter/PC-013853-particle-aging) · [Sources and checks](README.md)
