# Research session excerpts for PC-13825

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

The point receiver fixes launch angle rather than arrival angle. I propagated the corresponding delay distribution through the actual sample weights and then tested whether matching an interval slope also matched local slopes.

## Earlier working manuscript

Endpoint selection of a randomly deflected ray subtracts its mean angle. The delay is a quadratic form with the Neumann spectrum. Fold the delay CDF into the ten sample, zero-intercept fit to an initially switched-on power envelope. Compare the discrete logarithmic slope with the corresponding no-scattering lower bound. A late pick and a wider window should reduce the inferred slope contribution.

## Recorded events in the coordinating session

**2027-01-01 01:12:56 UTC** · Initial screening

    Checked both problem ID forms against Physics Commons submissions including open and closed issues. Search hits by issue number: none.

**2027-01-01 01:14:32 UTC** · Official source

    Read the statement and cited results from 6aaef94184e3d24930ca7bfbc33a21c2889f1af2 in data/commons/p/691.json. Target Origin of the steep travel-time decay of P-wave acceleration onset.

**2027-01-01 01:15:04 UTC** · Literature check

    P wave onsets 2026 predictable and unpredictable acceleration Hi-net B slope | Markov approximation envelope forward peak Gaussian heterogeneity travel time seismogram Sato time delay scattering · https://doi.org/10.1186/s40623-025-02357-9

**2027-01-01 01:15:33 UTC** · Literature check

    Sato P front "Markov" spherical wave broadening "Gaussian" seismogram theta function intensity 3D · https://link.springer.com/article/10.1186/s40623-025-02357-9

**2027-01-01 01:19:01 UTC** · Literature check

    Japan scattering heterogeneity epsilon correlation length P wave random 1 3 km RMS Hi-net velocity Japan crust Gaussian autocorrelation envelope | P-wave envelope B distance 0.1s slope attenuation numerical forward scattering Japanese full wave field ZiSIN · https://academic.oup.com/gji/article/178/3/1437/595001

**2027-01-01 01:31:18 UTC** · Literature check

    random heterogeneities Japan Hi-net B slope p wave 0.1 sec slope T attenuation Qp crust seismic forward scattering speed epsilon correlation · https://doi.org/10.1029/2005JB004036

**2027-01-01 01:32:37 UTC** · Working manuscript

    Read Eq. (2), Fig. 3 and the illustrative f/Q range in the study. Use all ten weights including the zero at the arrival.

**2027-01-01 01:32:45 UTC** · Remote CPU check

    Ran onset.py with Python 3. Output
    T 5 exponents at 1,2,3 percent [1.158, 1.209, 1.423]
    T 10 exponents at 1,2,3 percent [1.366, 2.002, 3.192]
    T 15 exponents at 1,2,3 percent [1.737, 3.349, 5.771]
    T 20 exponents at 1,2,3 percent [2.316, 5.037, 9.117]
    T 25 exponents at 1,2,3 percent [3.023, 7.062, 13.257]
    N 10 lag 0 exponent at 10s, 3% 3.191740629671239
    N 10 lag 0.02 exponent at 10s, 3% 2.7360286528058504
    N 40 lag 0 exponent at 10s, 3% 1.55962383848911
    T 5 matching rms (%) at f/Q .01 and .05 for 2,3,4 [4.301, 5.949, 7.31, 2.835, 4.961, 6.48]
    T 10 matching rms (%) at f/Q .01 and .05 for 2,3,4 [1.998, 2.857, 3.555, '-', 1.718, 2.657]
    T 15 matching rms (%) at f/Q .01 and .05 for 2,3,4 [1.222, 1.824, 2.302, '-', '-', 1.303]
    T 20 matching rms (%) at f/Q .01 and .05 for 2,3,4 [0.824, 1.305, 1.674, '-', '-', '-']
    T 25 matching rms (%) at f/Q .01 and .05 for 2,3,4 [0.567, 0.992, 1.296, '-', '-', '-']
    5-20 s secant 0.01 0 1.3399270106370396
    5-20 s secant 0.01 0.01 1.4804952043762163
    5-20 s secant 0.01 0.02 2.3625731571310125
    5-20 s secant 0.01 0.03 3.8437289116427986
    5-20 s secant 0.05 0 2.6996350531851974
    5-20 s secant 0.05 0.01 2.8402032469243745
    5-20 s secant 0.05 0.02 3.7222811996791707
    5-20 s secant 0.05 0.03 5.203436954190957


**2027-01-01 01:32:52 UTC** · Literature check

     · https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2005JB004036 https://www.jamstec.go.jp/es-repository/metadb/up/2194/2017TakemuraGJI.pdf

**2027-01-01 01:34:58 UTC** · Manuscript review

    Two independent angular components yield one reciprocal factor per cosine mode. The mean delay is β/6 and the original sample at the pick has zero regression weight. The square-root power derivative cancels the factor two from T². The script tests this derivative, local inverse examples and window changes.

## Revision · 2027-01-01 06:43:59 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/17671#issuecomment-8272511889)

Recomputed with a moving threshold and the picked travel-time axis. Included the pick derivative, both window tests, new inverse roots, an independent derivative check and comparison with Sato's spherical-wave work.

Conditional slope predictions and inversions using an envelope-defined arrival. Attribution to measured paths remains open.
