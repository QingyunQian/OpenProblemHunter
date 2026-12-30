# Host-by-host and paired ranks of Local Group quenching in SAGA DR3

**Partial result.** Conditional single-host and paired quenching ranks in SAGA DR3, including a host stellar-mass window test.

## What is being ranked

As [Mao et al., Fig. 3 and §5.2.2](https://arxiv.org/pdf/2404.14498) emphasize, the sample is lighter than M31 and mostly lighter than the Milky Way. Thus the all-host ranks are a descriptive baseline. C1 stellar masses span log values 10.100–10.939 in solar units. To test mass selection explicitly, use illustrative rounded targets 10.8 (Milky Way) and 11.0 (M31). They define a sensitivity grid, with no assumption of exact cross-catalog mass calibration. Restrict each single-host denominator to systems within the indicated tolerance and populated in Gold. For a pair require a bijection matching both masses. An exceedance requires one and the same assignment to meet both mass and both quenching cuts. Count a pair only once.

|Tolerance (dex)|MW|M31|Actual pairs|
|---:|---:|---:|---:|
|0.1|3/10|0/2|0/1|
|0.2|10/31|0/5|0/1|
|0.3|12/42|0/12|0/2|
|0.4|16/54|4/31|0/3|

These are the confirmed central Gold counts. The [output](check.txt) also covers mass bins and a satellite-mass shift. M31 comparisons select the low-mass side alone, so none identifies an exactly mass-matched population frequency. Zero of one eligible pair has very little force.

Use SAGA DR3's 101 Milky Way-mass hosts and 378 confirmed satellites. A draw is one observed host, or one physical pair, irrespective of its satellite count. Define the empirical upper rank at threshold $f$ to be the fraction of hosts **with a confirmed satellite in that mass bin** whose observed fraction is at least $f$. Ties count as high. Empty bins have no measured fraction. This targets the distribution of system fractions, including small-number scatter. It differs from drawing five objects independently from a pooled quenching probability.

Use the published SAGA definition for membership (projected distance within 300 kpc and the survey's velocity and membership cuts) and the confirmed C3 quenching indicator incorporating Hα and near-UV activity. Use the same target of negligible current star formation for both Local Group hosts, adopting the star-forming members identified in SAGA IV §3.2. Above $\log_{10}(M_\star/M_\odot)=6.75$ these are the Magellanic Clouds for the MW and IC 10 and M33 for M31. LGS 3 is below this limit. We test classification uncertainty below. The physical activity criterion is comparable, while identical-aperture line measurements are unavailable.

For the Local Group use confirmed galaxies in the specified Pace Local Volume Database snapshot with distance to the relevant host at most 300 kpc, including the SMC despite its LMC association. Use the database log stellar masses and supplement its dwarf table with M33 at 9.5 from SAGA IV. The membership list and quantities used are printed in [check.txt](check.txt). The database radii are spatial. Members of the sphere project inside the cylinder in every orientation. SAGA also admits projections from outside the sphere, and has lower sensitivity near the center. The principal estimate is for these observational catalogs. It is not an interloper-corrected 3D comparison. Below we vary the aperture, central mask, completeness and mass scale.

Pair hosts via C1's nearest MW-mass host ID, requiring a reciprocal match, one such companion within 1 Mpc on each side and both hosts observed. This gives five disjoint pairs. A pair reaches both thresholds if its **smaller** fraction reaches the smaller Local Group fraction and its **larger** reaches the larger one. Both must be populated in the bin. This exchange-symmetric event avoids multiplying marginal probabilities of two possibly correlated hosts. In particular the 18 hosts in the broader literature comparison with a nearby companion cannot all be counted as observed pairs.

## Results

Log mass intervals are left closed and right open, with an upper ceiling of 11 to retain all SAGA companions. SAGA's Gold sample starts at 7.5. Entries in the MW and M31 columns give quenched counts over total satellites. Tail entries count systems, not satellites.

| log mass | MW | M31 | MW tail | M31 tail | paired tail | conditional 95% interval |
|---|---:|---:|---:|---:|---:|---:|
| 6.75–7.5 | 1/1 | 5/5 | 12/70 | 12/70 | 0/2 | 0–.842 |
| 7.5–8.5 | 2/2 | 1/2 | 13/76 | 26/76 | 2/4 | .068–.932 |
| 8.5–11 | 0/2 | 3/4 | 54/54 | 5/54 | 0/2 | 0–.842 |
| Gold | 2/4 | 4/6 | 22/85 | 12/85 | **1/5** | .005–.716 |
| Gold and Silver | 3/5 | 9/11 | 12/96 | 7/96 | 0/5 | 0–.522 |

Intervals are exact two-sided binomial limits if eligible pairs are exchangeable independent draws with the same tail probability. They express how little precision five pairs provide, without accounting for survey selection or uncertainty in the thresholds. The bins reuse hosts and must not be multiplied as independent outcomes. In the high bin the MW is at the lower endpoint, so its upper tail is trivially unity. M31, by contrast, is in the upper 9.3%. The MW is high in the two lower bins, with about 17% of populated hosts reaching it. No pair has both hosts populated in all three disjoint bins in this sample. A joint three-bin conditional frequency cannot be estimated directly.

The actual Gold pair counts are

| Host pair | First | Second |
|---|---:|---:|
| pgc67782 / pgc67817 | 0/1 | 0/6 |
| nsa133115 / nsa133141 | 4/7 | 1/2 |
| nsa47117 / pgc26034 | 1/3 | 0/1 |
| nsa159488 / nsa159520 | 2/3 | 1/1 |
| pgc72009 / pgc72060 | 0/1 | 0/3 |

Only the fourth meets both Gold thresholds. Thus an analog exists in the matched paired catalog. The data do not establish that the true frequency is as low as one would infer from two independent rare ranks.

## Selection and sensitivity

**Spectroscopic incompleteness.** Use each host's C1 corrected minus confirmed Gold count, and subtract that excess from the corresponding Gold-plus-Silver excess to obtain Silver only. These corrections sum to 16.661 and 226.179, respectively. Gold contains 243 confirmed objects and Silver 117. The large Silver correction is a reason to use Gold as the primary integrated comparison. SAGA III discusses the modeled low-surface-brightness population in §5 and Appendix B. Its estimated missed count is not a list of confirmed galaxies.

As a sensitivity calculation conditional on observed support, let the additional count be Poisson with the corresponding C1 mean, independently across hosts conditional on those means. In a Gold sub-bin allocate up to the **entire** Gold correction to that bin. For Gold and Silver combined take their sum. Given $q$ quenched out of $n$, the smallest and largest possible fractions for a fixed additional count $k$ are $q/(n+k)$ and $(q+k)/(n+k)$. Both extremes are attained by assigning the missing objects all active or all quenched. Poisson CDF and survival functions integrate these inequalities without a simulation. For a pair the union of the two assignments of thresholds has probability $p_{1L}p_{2H}+p_{1H}p_{2L}-p_{1H}p_{2H}$, with $H$ the higher threshold and $L$ the lower. Independence is used for the **unobserved count draws only**. The confirmed pair fractions remain together.

The resulting expected Gold upper ranks range from .240 to .306 for MW and .124 to .160 for M31. The expected paired fraction ranges from .195 to .217. Extending to Silver broadens the corresponding ranges to .026–.419, .010–.123 and 0–.175. These are model sensitivities. Additional diffuse systems missed even from the imaging model or correlated incompleteness could move the results outside them.

**Visibility.** Apply a bright-surface-brightness restriction of 25.5 mag per square arcsecond using SAGA's effective $r$ brightness and a Local Group proxy $M_V+21.572+2.5\log_{10}(2\pi r_h^2)$ with $r_h$ in pc. This proxy ignores color and ellipticity conversions. M33 is retained as a bright member in this diagnostic and in the radial checks. Sagittarius and four of M31's five Silver objects are removed. The integrated Gold paired rank is still 1/5, while Gold plus Silver changes to 1/5. This tests the influence of diffuse membership without assuming identical completeness below the Gold limit.

**Radius and mass.** Excluding the innermost 20 kpc in both catalogs removes M32 and Sagittarius, and changes the high-bin paired result to 1/2 while leaving Gold at 1/5. Moving the outer limit to 250 kpc gives Gold 1/4 and empties the MW Silver bin. Capping masses at 10 leaves the Gold result 1/5. Lowering Local Group satellite masses by 0.2 dex takes Fornax (7.59) and Sagittarius (7.63) below the 7.5 threshold. This empties the MW 7.5–8.5 bin and changes the MW Gold fraction from 2/4 to 0/2. Its empirical upper tail changes from 22/85 to **85/85**. The ±0.2 dex host-window MW tail similarly changes from 10/31 to 31/31. The all-host integrated pair count stays 1/5. The all-or-none membership of a single low-count bin can dominate its apparent rank. The auxiliary tests use the same 300 kpc sphere versus cylinder convention when the outer limit is unchanged.

**Activity.** As a stress test, give NGC 185 and NGC 205 active status instead. The M31 Gold fraction falls to 2/6 and the Gold pair tail rises to 2/5. The need to match the star-formation diagnostic matters at least as much here as modest changes in the Gold incompleteness correction.

These calculations place the two galaxies separately and as a pair in a stated observed distribution. They support a high but not unprecedented Gold combination. In particular zero observed matches in a small or incomplete bin is weak evidence for a population anomaly.
