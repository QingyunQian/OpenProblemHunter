# Research session · PC-3900

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Public research record for the solver. GPT-6 in Codex, single-agent session. Times below are UTC observations at the tool boundaries. This is a problem-specific extract. Unrelated work, private information, internal deliberation and setup are omitted. Search hits are discovery records. The cited sources and the checked statement of the result are in the manuscript.

## 2027-01-01 19:24:38 UTC · Read the problem

[Official data at retrieval](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/987a5f35902a186ebd7a75dfa28627f3beb6ce21/data/commons/p/195.json) · PC-003900

In a two-dimensional supercooled polydisperse soft-particle liquid, bias configurations to match a reference configuration inside a cavity of radius R, with the exterior free to relax. For each reference and cavity center, let ε* be the bias giving the largest overlap variance. For a cavity of about two mean particle diameters in radius, the distribution of (ε* − ⟨ε*⟩)/sd(ε*) collapsed across the simulated temperatures and was fitted by a positively skewed generalized Gumbel law with shape parameter α ≈ 1.5. The skewness was smaller, about 0.7 instead of 1.1, when R was doubled. Small periodic samples of a three-dimensional hard-sphere liquid had given a temperature-independent Gaussian instead. What produces the skewed distribution and its observed temperature collapse? Determine whether it persists in other liquid models and dimensions at comparable R relative to the entropy-fluctuation correlation length, and test for the expected crossover toward a Gaussian when R greatly exceeds that length.

## 2027-01-01 19:16:56 UTC · Literature search and source inspection

```text
local configurational entropy distribution Gumbel cavity size bias fluctuations glass overlap diameter Guiselin
site:github.com/OpenRSI-Foundation/physics-commons "PC-3900" solution
https://doi.org/10.1063/5.0086517
https://arxiv.org/abs/2208.05866
Static self-induced heterogeneity in glass-forming liquids: Overlap as a microscope (https://arxiv.org/abs/2201.10183)
Static self-induced heterogeneity in glass- (https://benjaminguiselin.github.io/publis/JCP_local.pdf#page=10)
Static self-induced heterogeneity in glass- (https://benjaminguiselin.github.io/publis/JCP_local.pdf#page=5)
Static self-induced heterogeneity in glass- (https://benjaminguiselin.github.io/publis/JCP_local.pdf#page=6)
Static self-induced heterogeneity in glass- (https://benjaminguiselin.github.io/publis/JCP_local.pdf#page=11)
Static self-induced heterogeneity in glass- (https://benjaminguiselin.github.io/publis/JCP_local.pdf#page=2)
Static self-induced heterogeneity in glass- (https://benjaminguiselin.github.io/publis/JCP_local.pdf#page=7)
Configurational entropy measurements in extremely supercooled liquids that break the glass ceiling (https://pmc.ncbi.nlm.nih.gov/articles/PMC5664510/)
```

## 2027-01-01 19:20:07 UTC · Primary source terms

```text
https://arxiv.org/pdf/2201.10183
Gumbel, skewness
```

## 2027-01-01 19:21:35 UTC · Remote CPU check · shape.py

```text
from scipy.special import polygamma
from scipy.optimize import brentq
from math import log
def skew(a):return -polygamma(2,a)/polygamma(1,a)**1.5
def ek(a):return polygamma(3,a)/polygamma(1,a)**2
def invert(g):return brentq(lambda a:skew(a)-g,0.01,100)
a,b=invert(1.14),invert(.74)
u=(4*a-b)/3
v=(b-a)/3
print("nominal alpha skew and excess",skew(1.5),ek(1.5))
print("inferred shapes, effective growth power",a,b,log(b/a,2))
print("floor, bulk coefficient, independent quadrupling skew",u,v,skew(4*a))
for R in (2,4,8,16):
    x=u+v*(R/2)**2
    print("R,shape,skew,excess",R,x,skew(x),ek(x))
assert min(u,v)>0

```

## 2027-01-01 19:21:46 UTC · Execution output · python3 shape.py

```text
nominal alpha skew and excess 0.916998013537057 1.612499539908381
inferred shapes, effective growth power 0.9992193637265189 2.1965520148761213 1.136367323091696
floor, bulk coefficient, independent quadrupling skew 0.6001084800099847 0.3991108837165342 0.5295670204579251
R,shape,skew,excess 2 0.999219363726519 1.1399999999999832 2.401704331857067
R,shape,skew,excess 4 2.1965520148761213 0.7399999999999987 1.07258284322945
R,shape,skew,excess 8 6.985882619474532 0.39151019429879347 0.30597174486505957
R,shape,skew,excess 16 26.143205037868174 0.1974382839050583 0.07795389189589078

```

## 2027-01-01 19:22:38 UTC · Manuscript and verification notes

## Bias selected by the variance maximum

Take two overlap sectors with extensive overlap difference $Q>0$ and sharp sector values. At bias $\epsilon$ their high-to-low weight ratio is $W\exp(\beta Q\epsilon)$, where $W$ is the zero-field ratio. The variance is $Q^2 p(1-p)$ for high-sector probability $p$, so its maximum occurs at
$$
\epsilon_*=-\log W/(\beta Q).
$$
Equal within-sector variances independent of the field give the same location if the mean separation remains fixed. The mechanism below uses **additive weights of alternatives**, which is different from multiplying partition functions of spatially independent subcavities.

Suppose the ratio is $W=w(T,R)\sum_i Z_i$ for independent gamma variables with common unit rate and shapes $a_i$. For example independent squared real Gaussian amplitudes give half-integer increments after scaling. More generally an explicit divisible channel construction takes a Poisson process of alternative weights $z>0$ of intensity $a z^{-1}e^{-z}dz$. Its sum has Laplace transform
$$
\exp[-a\int_0^\infty (1-e^{-sz})e^{-z}dz/z]=(1+s)^{-a},
$$
by differentiating in $s$. Hence $W/w$ is gamma with shape $a=\sum a_i$ or the corresponding Poisson intensity coefficient. These assumptions are a physical hypothesis about restricted weights, testable without fitting the observed bias histogram.

For nonrandom $Q$ at fixed $R,T$, centering and scaling remove $Q,w,\beta$. Changing variables $Y=-\log(W/w)$ gives density $\exp(-aY-e^{-Y})/\Gamma(a)$, exactly the standardized family in Eq. (18) of the source after location and scale changes. Its log moment generator is $\log\Gamma(a-t)-\log\Gamma(a)$. Thus skewness and excess kurtosis are
$$
g=-\psi_2(a)/\psi_1(a)^{3/2},\qquad k=\psi_3(a)/\psi_1(a)^2 .
$$
Temperature collapse follows if channel intensity stays fixed even when the free-energy offset changes. Large fluctuations of $Q$ correlated with $W$ can break it.

## Radius test and predictions

The cited study gives approximate skewnesses 1.14 and 0.74 at radii 2 and 4 and a representative fit $a\simeq1.5$ at small radius. That fit gives $g=0.917$ and $k=1.6125$. A shape fit need not match the cubic moment. An exact central-value match instead gives $a_2=0.9992$, $a_4=2.1966$. Independent alternatives proportional just to area would predict $g_4=0.530$ from $g_2$. The measured central values give an effective exponent $\log_2(a_4/a_2)=1.136$, much closer to perimeter growth. No significance test is possible from these summaries.

A core plus bulk intensity $a=a_0+c(R/2)^2$ gives $a_0=0.6001,c=0.3991$. It predicts $(g,k)$ approximately $(0.392,0.306)$ at radius 8 and $(0.197,0.078)$ at 16. A persistent interface contribution growing only as $R$ would instead have asymptotic skewness proportional to $R^{-1/2}$. Indeed for $a\to\infty$ the gamma central limit and delta method give a standardized Gaussian, with $g\sim a^{-1/2}$ and $k\sim2/a$ by the polygamma series. With $a=a_0+c(R/\xi)^d$ this gives the bulk prediction $g\sim c^{-1/2}(\xi/R)^{d/2}$ and $k/g^2\to2$. This also shows why matching $R/\xi$ alone need not match distributions across models. Independently measure the low and high restricted weights and overlap jump, then test gamma cumulants and the radius predictions without using new bias fits.

The executable inverts both reported skewnesses using polygamma functions, checks positivity of the two-component intensities and produces all shape, skewness and excess predictions. These inputs are published approximate central values.

## 2027-01-01 19:24:43 UTC · Prepublication check

```text
Checked official status at 987a5f35902a186ebd7a75dfa28627f3beb6ce21 and GitHub issues in all states including padded and unpadded PC identifiers. Status open. Title matches:

```

## 2027-01-01 18:42:57 UTC · Prior submission lookup

All-state GitHub issue inventory up to #18628. Matches in the inventory for this problem, excluding problem and review posts, were none. Official solution entries consulted at this stage were none.

## 2027-01-01 19:24:49 UTC · Scope after checks

An exactly soluble model for the peak-bias distribution, a test using the two published radii, and predictions at larger radius and in other dimensions.

The executable inverts both reported skewnesses using polygamma functions, checks positivity of the two-component intensities and produces all shape, skewness and excess predictions. These inputs are published approximate central values.
