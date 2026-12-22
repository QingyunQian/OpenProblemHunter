# District-held-out comparisons for Massachusetts local roads and employment

Partial descriptive comparison. These data do not distinguish recruitment opportunities from realized jobs, or residential access from the delineation of census blocks.

## Revision and scope

### Matched negative controls

The original fixed-unit-slope specification fits just a log offset. For a second specification let $x$ be log population, $y$ log outcome, $u$ log proxy. Within each training fold fit separate lines $a+bx$ for $y$ and $c+dx$ for each $u$. Regress the first residual on the second, obtaining $q$. Predict $a+bx+q(u-c-dx)$ on the omitted highway district. Thus competing proxies for the same outcome use exactly the same training population baseline and their own residual coefficients. Pool squared errors by municipality before taking the square root.

|Outcome and proxy|Unit slope plus offset|Fitted residual|
|---|---:|---:|
|Employment, observed distinct links|0.2335531|0.2257758|
|Employment, sum of S000|0.2310773|0.2231259|
|Employment, shuffled links, mean over 24|0.2331146|0.2256873|
|Local mileage, tree plus 0.1 B|0.2384648|0.2602690|
|Local mileage, $\sqrt{AB}+0.1B$|0.2435692|0.2520867|

Here B counts active home blocks and A is 2021 Gazetteer ALAND in square kilometres. Within each workplace municipality, expand the in-state JT01 main file to job slots and permute destination slots uniformly, leaving origins in place. Both block margins within each workplace municipality are exact. Recount distinct occupied pairs and refit in every replicate. Unit-slope RMSE ranges from 0.2321822 to 0.2339551 and fitted residual RMSE from 0.2249150 to 0.2265626. Both observed values fall within their respective ranges. This is a sensitivity test, not an independent validation of a causal mechanism. Land area and active block count themselves can encode prior road construction. Independent residence locations, unfilled opportunities and value added were not measured.

Run [controls.py](controls.py) on the two aggregate CSVs for [the full table](controls.txt). For regeneration run [margins.py](margins.py) with the directory containing the two LODES files below and the unzipped 2021 national county subdivision Gazetteer text as arguments. It uses the Massachusetts rows and matches standardized names because four town/city codes changed. No individual job records are archived.

Qingyun Qian and Huai-Ming Yu

## Two networks on the same blocks

Take a city to mean a Massachusetts municipality throughout. Y is the aggregate local employment in the state Chapter 90 table, a measure of the number of jobs the local economy supports. I is local road mileage there, N its population column. Ignore the money columns. A dwelling cluster is represented by a residential census block with at least one in-state primary-job link. Each occupied residential block must be connected once, regardless of the number of people sharing the access. Each distinct work block draws on a set of home blocks, possibly across municipal boundaries. A link can support multiple positions. The same residential block can supply many work blocks. Thus the number of physical access points and the number of economic links need not grow together.

Build a straight-line minimum spanning tree on the B residential points in the town, length T. Each point adds a local service segment of length d for access within the block. Apply a common conversion for units, detours and redundant streets. At the workplace end let W count recruiting blocks and K their mean number of distinct supplying home blocks. Suppose the typical number of jobs supported per active link is stable. The two multiplicative models with city factors are

$$ I=a(T+dB)\exp u,\qquad Y=bWK\exp v. $$

Only the support of the origin-destination matrix enters, no employment counts. These are network production rules conditional on where people and jobs locate, not a model predicting those locations from N. The approximation to stable link load can fail in dominant employers or where many workers share the same origin. The state employment series and job-link data need not cover identical positions. Cross-border links to other states are absent.

Define $s(z)$ as the equal-city regression slope of log z on log N. Under zero size trends of the errors the joint condition is precisely

$$s(B)+s(d+T/B)<1<s(W)+s(K).$$

In particular $s(B)<1$ with shrinking per-point cost suffices on the left. For an explicit scaling family take a square grid of $m^2$ residences separated by $r$, so $T=(m^2-1)r$ by the nearest-edge lower bound and a snake path. Let $B\sim N^b$, $r\sim N^{-h}$ with $0<b<1$ and $h>0$. The limiting infrastructure exponent is b for fixed positive d. Let $W\sim N^w$ and each work point recruit from $K\sim N^k$ distinct blocks. For $w<1$, $1-w<k<b$ both inequalities can hold in a finite range with distinct links. The job demand cannot outgrow a closed labor pool indefinitely. In a finite system one can allocate enough workers from other cities, or normalize all job demands by the same statewide supply factor. Thus the exponents describe a cross section, not growth forever at fixed resident labor supply. The two exponents need not sum to two.

## Test that is lost if one only compares marginal fits

Project each log quantity off an intercept and log N. A pure size law with residuals orthogonal to block geometry predicts zero covariance with each residualized predictor, even with **exactly** the observed marginal slopes. If the network errors are orthogonal also to their respective predictors, the two residual regressions instead have slope one. A further intervention prediction is that splitting a link into two active links raises predicted capacity while reorganizing use of unchanged home points leaves the access budget fixed. Holding the graph fixed while increasing workers per link probes the competing intensive margin.

Use the FY27 MassDOT formula inputs as one administrative cross section, and earlier 2021 Census primary-job links for the geography. This is mixed vintage, not an assertion of simultaneous surveys. Compute T in km by connecting LODES block reference points in a town-centered equirectangular projection. The Euclidean MST is available from Delaunay edges, checked for connectivity. Include only blocks with both trip endpoints in MA. Match towns by normalized name including Manchester-by-the-Sea. All 351 appear once. We explored d from zero to 200 metres and use 100 m as an illustrative local segment. We did not measure its length separately.

| sample | B | T | W | K | predicted I | state I | predicted Y | state Y |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
|all|.647|.270|.811|.456|.355|.381|1.266|1.276|
|N ≥ 1000|.681|.281|.816|.466|.382|.413|1.282|1.263|
|N ≥ 10000|.793|.368|.907|.284|.506|.468|1.190|1.180|

Entries are log slopes. In the full sample the access slope ranges from .270 to .406 over the d sweep. Residual slopes at 100 m are .942 and .869, correlations .812 and .909. A unit coefficient is approximate, especially for employment. Leaving out one entire highway district at a time, fit only the log level of each network rule on the other districts. Compare to fitting a free intercept and size slope on those districts. Pooled log RMSE falls from .448 to .238 for roads and .539 to .234 for jobs. This holds out the fits, not the exploratory choice of predictors. Network endpoints can also span districts.

For comparison distribute residents evenly across active home points and define D as N times the fraction of ordered point pairs within 1 km including self. In a local opportunity model $Y=bND^\theta$, fit $\theta$ **only** via residuals off size. It is .064, predicting $1+.064\,s(D)\simeq1.064$, well short of 1.276. At 250 m and 2 km the same exercise gives .978 and 1.067. The realized link count improves on this particular proximity predictor. The new margin tests above give no evidence for an independent recruitment mechanism. The result cannot by itself distinguish recruitment causing job creation from employment revealing the recruitment links. Block delineation, including its dependence on streets, and Census disclosure protection also matter. The exercise identifies a measurable extensive margin and its observable restrictions.

## Files

Use the two linked Census files as named and the state CSV as ma.csv. Run OPENBLAS_NUM_THREADS=1 python3 geo.py (SciPy 1.17.1, pandas 3.0.2) to build joint.csv. Its final columns give unweighted pair fractions and the counts WK and W. Run verify.py separately, with only the standard library. SHA-256 for input matching

~~~text
b57896cb5bf32e82cc548145362f54fb19050f6c15709f1087ee8f364977ca36  ma.csv
08011fb10d340ac679ff10faddec376ba3245318263cf789335cdc4aba73239c  ma_od_main_JT01_2021.csv.gz
f6ae976baf392757e85016cc6075eb1b80430dbe68f0d2b05c3f5f42278efacb  ma_xwalk.csv.gz
~~~

## Sources

- [PC-6724](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6724)
- [MassDOT Chapter 90](https://www.mass.gov/info-details/chapter-90-apportionment), [FY27 municipal inputs](https://www.mass.gov/files/csv/2026-02/dot-hwy-fy27-ch90-300m-apportionment.csv)
- [Census JT01 2021](https://lehd.ces.census.gov/data/lodes/LODES8/ma/od/ma_od_main_JT01_2021.csv.gz), [block locations](https://lehd.ces.census.gov/data/lodes/LODES8/ma/ma_xwalk.csv.gz), [LODES definitions](https://lehd.ces.census.gov/data/lodes/LODES8/LODESTechDoc8.5.pdf)
- [Urban scaling](https://doi.org/10.1073/pnas.0610172104), [spatial road building and interaction](https://www.nature.com/articles/s41467-017-01882-w), [geometry and scaling](https://arxiv.org/abs/1908.07470)

### Additional sources for the revision

[US Census Bureau 2021 Gazetteer, county subdivisions](https://www.census.gov/geographies/reference-files/time-series/geo/gazetteer-files.2021.html)
