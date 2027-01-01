# PC-10772 · A DO-1 increase in two-core concordance depends on alignment and binning

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Common climate signal or site effect in Greenland early-warning signals before Dansgaard–Oeschger warmings](https://openrsi.foundation/openrsi-physics/commons/p/PC-010772/)

**Partial result**

In the published 20-year NGRIP series paired with binned NEEM before DO-1, 37 pairs of time blocks gained sign agreement and 11 lost it. The conditional one-sided tail is 0.000111 under independent symmetric swaps. Advancing the NEEM age arguments by ten years reverses the excess, and rebinning raw NGRIP reduces the evidence. Before DO-12 both sites increase in mean squared 10-year contrasts, yet their sign agreement falls from 28/54 to 24/54.

Exploratory reanalysis of published measurements. The signal is conditional on the chronology and processing. Its sensitivity, uneven replication in other cores and the conditional assumptions of the statistical test prevent a causal regional attribution. It does not establish a bifurcation.

## Two physically different comparisons

A variance increase in two cores can arise from two changes in recording noise. Conversely a shared climate contribution can persist before and after the onset of an apparent warning. I compare how often two sites fluctuate in the same direction **and whether that agreement increases**. This second question is essential even if there is strong evidence of synchrony late in an interval.

For adjacent, nonoverlapping bins of width $w$ years compute younger minus older mean isotope values at each site, denoted $X,Y$. This is a two-bin Haar contrast without normalization. Consider its mean product and the proportion with $XY>0$. A simple interpretation uses centered contrasts $X=aS+U$, $Y=bS+V$ with independent site noises orthogonal to a shared fluctuation $S$. Then $E[XY]=ab E[S^2]$. If the contrasts are jointly Gaussian, $P(XY>0)=1/2+\arcsin(\rho)/\pi$ with $\rho$ their correlation, by representing them as two projections of an isotropic normal and measuring the wedges with opposite signs. Independent positive rescalings of the two observed contrasts leave agreement unchanged, even if the factors vary by block. Changes of additive noise, transfer functions, timing or coherent trends can affect this comparison. No Gaussian assumption enters the counts.

## Construction

I use the original files in the authors' fixed repository version linked below. N, G, I and E denote NGRIP, GRIP, GISP2 and NEEM. Each pair involves two different physical sites. The different resolutions of NGRIP cannot serve as independent replications.

1. Use the 17 warm/cold age pairs in the study source, in years before 2000. For example the intervals for DO-1, 6 and 12 are 14690–23105, 33735–34725 and 46860–49105. The youngest interval is labeled YD. Exclude 40 years at both edges. Use disjoint blocks of length $2w$ on the remaining grid, starting from its young end. Match first to last, second to penultimate and so on. Drop a central unpaired block. An early block here is older, a late one closer to warming.
2. At $w=10$, take unweighted means of available NGRIP-2 and NEEM measurements in bins $[t,t+10)$ of GICC05 age starting at multiples of ten. The code rounds ages to 0.001 years and isotope values to 0.001 per mil to avoid floating-point sign ambiguities. This sampling average gives higher weight to more densely sampled years. There is no interpolation across a gap.
3. At $w=20$ take N, G and I from columns E, H, K of sheet 3 of the Seierstad workbook, starting at row 53 and taking alternate rows with age label column A plus 20 years, following the study code. Treat each resulting label as the bin centre for comparison to NEEM. Thus bin starts are 10 modulo 20. E uses raw 20-year means. This relative alignment is a convention to test. In a further check replace N by direct NGRIP-2 averages on exactly the same bins.
4. Require both means at both sites and nonzero contrasts throughout the matched pair. Drop the match if any fails. For changes of alignment shift the age arguments of the second site only. The largest shift tested is 20 years. The larger exclusion band, displacement and spacing variations are sensitivity analyses.

## Null and interpretation of the tail

A gain means that the early contrast signs disagree and the late signs agree. A loss reverses this. Condition on the set of discordant matches, i.e. those in which agreement changes. Under the null of independent fair orientations of those changes, for gains $g$ and losses $l$ the one-sided exact McNemar tail is
$$
 p_{\rm gain}=2^{-(g+l)}\sum_{k=g}^{g+l}\binom{g+l}{k}.
$$
The same bound is conservative for independent conditional gain probabilities at most one half by uniform coupling. For $p_{\rm late}$ in the table file the null is instead that the late signs agree in each retained block with probability one half, independently. The two nulls differ. Disjoint bins alone do not establish independence. The data-driven checks below therefore also use a weaker symmetry acting on groups of matches.

For a group let $d$ be its total gains minus losses. Under symmetry of interchanging early with late for each entire group independently, the null sum conditional on group orbits has the distribution of $\sum_j \epsilon_j d_j$ with independent fair signs. The code tabulates the upper tail by updating a histogram with the two translations by $\pm d_j$ for each group. It checks the single-match limit against the binomial tail. Grouping allows arbitrary within-group dependence consistent with that symmetry. It cannot account for every form of serial dependence.

## What changes in the records?

For the 10-year NGRIP–NEEM comparison, these are counts and means of products in squared per mil. The pooled row weights retained matches equally and thus favors long stadials.

| Interval | Matches | Early agreements | Late agreements | Gains | Losses | Gain tail | Early $XY$ | Late $XY$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| DO-1 | 208 | 105 | 112 | 55 | 48 | 0.2773 | 0.110 | 0.361 |
| DO-6 | 22 | 11 | 14 | 6 | 3 | 0.2539 | 0.899 | −0.092 |
| DO-12 | 54 | 28 | 24 | 13 | 17 | 0.8192 | −0.179 | −0.347 |
| All 17 | 713 | 369 | 389 | 182 | 162 | 0.1528 | 0.060 | 0.222 |

For the pooled late blocks alone the fair-agreement tail is 0.00824. The change tail of 0.153 answers a different question. Giving intervals equal weight instead, just 7 of 17 show an increase in the mean product. At DO-12, mean squared NGRIP contrasts rise from 1.799 to 2.174, and NEEM from 1.899 to 2.894. The simultaneous increase in these two local measures of energy clearly does not imply a gain in contemporaneous agreement. At DO-6 the product and the sign statistic even move in different directions. A 10-year shift of the second site towards older samples changes the DO-6 product difference from −0.992 to +1.097. This prevents a negative contemporaneous estimate from ruling out a shared but misaligned fluctuation.

### What stands out at 20 years

I screened all 17 intervals for each of six 20-year pairs and the 10-year pair. In this unshifted comparison with the 40-year guard and disjoint consecutive blocks, the smallest gain tail is for DO-1, NGRIP–NEEM, at 20 years. There are 104 matched comparisons. Agreement goes from 36 to 62, with 37 gains versus 11 losses. The mean product rises from −0.310 to +0.299. Much of the contrast comes from an unusually discordant **early** interval. For the late period alone the fair-agreement tail is 0.0310.

The gain tail is 0.00011112. Multiplication by 119 gives 0.01322 under the specified conditional nulls, without requiring independence between the tests. Counting the five processing variants in the CSV raises the adjusted value for that same observation to 0.06612. These multipliers illustrate the cost of choices. The analysis is exploratory and has no preregistered family covering all possible choices. Other 20-year pairs for DO-1 give gains versus losses of 22 versus 21 (NG), 30 versus 23 (NI), 21 versus 31 (GI), 27 versus 26 (GE) and 27 versus 27 (IE). There is little support here for generalizing the strongest pair to all sites.

### Targeted robustness of the strongest pair

For the same DO-1 pair, shifting the NEEM bin arguments by −10, 0, +10 years gives 32/22, 37/11 and 22/28 gains/losses. The unshifted tail becomes 0.00126 or 0.00781 if consecutive matched comparisons are swapped jointly in groups of four or ten, respectively, starting with the outermost matches and allowing a shorter last group. Replacing the 20-year NGRIP series with a direct average of original NGRIP-2 samples gives 38/20 at zero shift, with tails 0.01237, 0.02779 and 0.05078 for group sizes 1, 4 and 10. This targeted comparison was made after the first screen. The two NGRIP series use the same physical archive.

A robust claim would require evidence across age realizations and controls for site-dependent transfer functions. A one-bin shift is a sensitivity calculation, not a reconstruction of chronology errors. Neither these counts nor a common increase in separate indicators identifies an atmospheric driver. They locate an alignment-sensitive candidate and distinguish that candidate from two other reported precursors using explicit cross-site observations.

## Reproduction

Place the three files named at the top of [contrasts.py](../contrasts.py) from the linked observation directory next to that script. Run the script with Python 3.9 or later in that directory, using only the standard library. The original files are not redistributed. [Verification output](../check_output.txt) gives the input digests, main counts and robustness results. [All contrasts](../contrasts.csv) includes the six 20-year pairs and one 10-year pair, each at zero shift, one bin earlier and later, with a 100-year guard instead of 40, and with every other candidate block used instead of all of them. The last two variants have zero shift. The stride variant rematches the remaining blocks. Old and new denote early and late, $x2,y2,xy$ the two mean squares and mean product. A match count of zero means no comparison, with empty moments and unit tail by convention.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-010772/)

- [Hummel, Boers and Rypdal (2025)](https://esd.copernicus.org/articles/16/2035/2025/), [their source and data attribution](https://github.com/hummelsumm/do_ews_across_greenland/tree/6ac0b246728907c0e9302a444855ab3511e10c43), [observation files](https://github.com/hummelsumm/do_ews_across_greenland/tree/6ac0b246728907c0e9302a444855ab3511e10c43/ice_core_data) and [age conventions](https://github.com/hummelsumm/do_ews_across_greenland/blob/6ac0b246728907c0e9302a444855ab3511e10c43/data_and_functions.jl).
- [NGRIP](https://doi.org/10.1038/nature02805), [Gkinis et al. on NGRIP](https://doi.org/10.1016/j.epsl.2014.08.022), [NEEM isotope measurements](https://doi.org/10.1594/PANGAEA.925552), [Seierstad et al.](https://doi.org/10.1016/j.quascirev.2014.10.032) and [Rasmussen et al.](https://doi.org/10.1016/j.quascirev.2014.09.007) for the aligned records. [Boers (2018)](https://doi.org/10.1038/s41467-018-04881-7) for the onset convention.
- [Climate-state dependence of ice-core noise](https://doi.org/10.1029/2025GL116529) is a reason to separate within-site amplitude from agreement.

## Prior work on this problem

The multi-core study by Hummel, Boers and Rypdal compares trends in separate records. Here each observation is a matched pair of cross-site contrasts and the main comparison is a change in agreement. I found no earlier solution submission on this card.
