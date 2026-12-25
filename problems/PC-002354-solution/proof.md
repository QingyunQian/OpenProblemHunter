# A conditional look-elsewhere probability for a square-root quark mass rule

**Refined answer.** For the primary family the probability estimate is **1.06389%** with 95% simulation interval **1.06369–1.06410%**. [First-target integration](precision.md) handles overlaps analytically in the omitted variable and gives a much more precise calculation. Its updated 2026 result is **9.2393%**. The direct simulations below are independent checks, with wider intervals.

In the direct calculation, **42,329 of 4,000,000** noisy null spectra have a match at least as close as the original central values. That is **1.0582%**, with a 95% binomial Wilson interval of **1.0482–1.0683%** for Monte Carlo error only. At the rounded tolerance 0.04% the frequency is **1.1748%**. These probabilities are conditional on a stated search and hierarchy model. Their interpretation changes appreciably if one changes the mass inputs or the way precision is defined.

## Inputs and statistic

I use the PDG 2025 quark summary table to reconstruct the numbers in Eq. (10) of the posing paper and keep the 2026 update separate. All entries below are MeV. Use the modified minimal-subtraction scheme at 2 GeV for $`u,d,s`$, and at each quark's own running mass for $`c,b`$. These are the disparate reference points of the empirical test. No common-scale running or choice of scale by minimization is made.

| Edition | u | d | s | c | b |
|---|---:|---:|---:|---:|---:|
| 2025 | 2.16 ± 0.07 | 4.70 ± 0.07 | 93.5 ± 0.8 | 1273.0 ± 4.6 | 4183 ± 7 |
| 2026 | 2.16 ± 0.07 | 4.70 ± 0.07 | 92.9 ± 0.7 | 1272.9 ± 4.5 | 4186 ± 6 |

The tabulated widths for these five are at **90%** confidence. For a six-flavor extension only I include the top running mass inferred from cross sections, 162500 with upper/lower widths 2100 and 1500 (PDG top listing). In that extension I approximate its log error by a symmetric one-sigma width from 1800 MeV. The direct kinematic top mass does not enter.

For each ordered triple of distinct labels use the **signed mass residual**


```math
R_{ABC,r}=\frac{\big[(r+1)\sqrt{m_A}+(r-1)\sqrt{m_B}\big]^2}{m_C}-1,
 \qquad T_{\mathcal F}=\min_{(A,B,C,r)\in\mathcal F}|R_{ABC,r}|.
```


The primary family contains the $`5\cdot4\cdot3=60`$ permutations of three different flavors out of five, and $`r=2,3,4,5,6`$, hence 300 nominal tests. This includes swapping the two inputs. It excludes degenerate $`r=1`$, negative or fractional coefficients, other powers, scheme choices and other sum rules. The limit six is a choice of small integers, not a reconstruction of all historical trials. There is a useful exact reduction to 100 trials for the minimum in the primary family.

For ordered square roots $`x\le y\le z`$ let $`U`$ be the linear predictor using $`x,y`$ in either fixed order, $`V`$ the predictor with $`y`$ replaced by $`z`$. The larger-input exchange has $`V=U+a(z-y)`$ for $`a\ge1`$ and $`U\ge y`$. If $`U/z\ge1`$, certainly $`V/y\ge U/z`$. Otherwise $`V/y\ge z/y\ge z/U`$ and $`(z/U)^2-1\ge1-(U/z)^2`$. The same argument applies when exchanging $`x`$ and $`z`$. Thus the minimum over all triples really is obtained among the 100 largest-target trials. Ties are harmless. For a fixed ordering the positive predictor is linear increasing in $`r`$, so test the two bracketing integers clipped to the allowed interval. The code checks this reduction against all ordered permutations on independent test arrays.

With the 2025 reference values the $`s,c,b,2`$ prediction is 4184.5043478 MeV and


```math
\delta_0=|R_{scb,2}|=0.000359634\ldots .
```


This is also the primary scan minimum. The event is $`T_{\mathcal F}\le\delta_0`$, with the threshold computed at full precision. For wider families I distinguish beating this fixed benchmark from beating the *new family's own observed minimum*.

## Hierarchical null and error model

Draw five independent uniforms on $`[0,\ln(10^4)]`$ and assign their order statistics as log masses in increasing flavor order $`u,d,s,c,b`$ in MeV. This is a simple hierarchy without any preferred algebraic relation. Its log span roughly accommodates the five-flavor data. A common rescaling drops out. To each true mass apply an independent multiplicative error $`\exp(\tau_i Z_i)`$, with $`Z_i`$ standard normal and


```math
\tau_i=\operatorname{asinh}(w_i/m_{i,{\rm ref}})/1.64485362695
```


using the quoted 90% half-width $`w_i`$. The median is the true value and the equal-tail 90% interval has the indicated **relative half-width**. The same relative precision is assigned to that label in every synthetic hierarchy. The ordered labels are assigned before noise and all permutations are scanned after noise. This is a transparent proxy for experimental precision, not a joint PDG likelihood.

Use one hit per simulated spectrum regardless of how many relations match. This retains trial correlations and requires no effective independent-trial count. For each null row below use 4,000,000 independent spectra. Columns within a row share spectra. The first three probability columns use $`\delta_0`$ throughout, in percent.

| Hierarchy | r=2 | r=2 through 6 | r=2 through 10 | r=2 through 6 at 0.04% |
|---|---:|---:|---:|---:|
| Five, four log decades | 0.3216 | 1.0582 | 1.4649 | 1.1748 |
| Five, six log decades | 0.2516 | 0.9858 | 1.5379 | 1.0918 |
| Five, independent gamma log gaps | 0.3186 | 1.1318 | 1.5662 | 1.2575 |
| Six including top, six log decades | 0.5042 | 1.9642 | 3.0552 | 2.1825 |

Six decades uses the same lower endpoint with upper endpoint $`10^6`$ MeV. The gap model fixes the first mass to one and uses four independent differences of successive **natural log masses** with gamma shape 2 and scale 0.9, favoring separated neighbors and giving mean log span 7.2. The six-flavor row has 120 ordered triples and 600 nominal tests for the primary $`r`$ range. At the primary tolerance and range the 95% simulation intervals for the last three rows are respectively 0.9761–0.9955%, 1.1214–1.1422% and 1.9507–1.9779%.

For a genuinely fixed $`s,c,b`$ assignment and $`r=2`$, only 767 hits occur under the noisy primary null, **0.01918%** (0.01787–0.02058%). Thus treating the noticed formula as fixed in advance has a large effect. Extending to ten also illustrates the distinction between two questions: there is an even closer central relation $`(u,d,c,10)`$ with residual 0.000053711. At **that** threshold the five-flavor, four-decade scan through ten gives 8,842 hits or **0.2211%** (0.2165–0.2257%). The other 1.4649% figure uses the originally asked benchmark. None of these numbers accounts for selecting among scan definitions after seeing the data.

## Uncertainty in the observed benchmark

There are two different uses of errors. The preceding null includes noise on the simulated measurements. To assess whether the observed closeness is robust, independently perturb the **observed** masses around the printed medians with that same prescription, with 500,000 draws for each row. This sensitivity analysis is conditional on the printed inputs. It is not a second frequentist correction or an inference of the true masses from a fitted prior.

| Input / stress test | Signed named residual, 5%, median, 95% | Fraction within 0.04% | Median absolute named residual |
|---|---|---:|---:|
| 2025 independent | −0.004271, 0.000361, 0.005023 | 11.25% | 0.001917 |
| Log errors pairwise correlated 0.5 | −0.004024, 0.000354, 0.004768 | 11.78% | 0.001822 |
| Using listed widths as one sigma | −0.007231, 0.000361, 0.008008 | 6.90% | 0.003131 |
| 2026 independent | −0.007410, −0.003275, 0.000870 | 5.41% | 0.003303 |

The correlation test adds a common normal with equal variance to each independent normal and divides by $`\sqrt2`$. The one-sigma row deliberately inflates the first five errors. For another sensitivity summary, pair each independent perturbed 2025 datum with a fresh noisy primary null spectrum. The fraction with a null minimum at most the perturbed **named** tolerance is 6.3734% (6.3060–6.4414%), and with the perturbed **scan minimum** it is 6.3692% (6.3018–6.4372%). These average over a random benchmark, unlike the headline fixed-threshold result.

The PDG 2026 central values alone give a prediction 4172.2709 versus 4186 MeV, signed residual $`-0.00327977`$. It is still the five-flavor minimum through six. Repeating the primary calculation at this **updated** threshold and precision gives **9.2379%** (9.2096–9.2663%). Changing the threshold alone while retaining 2025 null errors gives 9.2195%. Most of that difference from 1.0582% is a change in the observed tolerance.

## Independent check and interpretation

Without measurement noise, let $`k=\ln(m_c/m_s)`$ and $`h=\ln(m_b/m_c)`$, and $`L=\ln(10^4)`$. The joint density of the two top gaps for five uniform log masses is $`20(L-k-h)^3/L^5`$ on the positive triangle. This follows by integrating out the two lower order statistics and the absolute location of the third. The named predicted ratio is $`(1+3e^{-k/2})^2e^{-h}`$. Thus at fixed $`k`$ integrate over


```math
2\ln(1+3e^{-k/2})-\ln(1+\delta_0)
 \ \le h\le\
 2\ln(1+3e^{-k/2})-\ln(1-\delta_0)
```


intersected with $`[0,L-k]`$. The analytic $`h`$ integral and Gauss–Legendre quadrature in $`k`$ give 0.000188894, consistent with 747 noiseless named hits in four million. The noiseless primary family has frequency 1.07245%. The included code gives counts, marginal Wilson intervals and the seed, with additional checks at both quadrature orders. For the observational perturbations the fractions have binomial Monte Carlo standard errors below 0.071 percentage points.

The named equality is more precise at the old central values than is typical under these finite nulls. Its exact visual precision is fragile to the measurement inputs. A probability for an unrestricted search over physical numerology cannot be recovered from this finite exercise, and no probability of a theory being true is implied.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
