# PC-3750 · A vibronic cavity fit and the ambiguity of excited-state relaxation

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-003750/)

The measured Atto647 spectra admit a red-sideband cavity model with unchanged vibrational relaxation rates. The two maxima, their movement and the normalized shapes in the resolved interval can be fitted. Integrated spectra do not identify a percentage of redistribution caused by relaxation.

[Derivation and results](proof.md) · [Reproduction script](verify.py) · [Run output](check.txt) · [Research record](log.md)

## Reproduction

Run `python3 verify.py` with NumPy and SciPy. No network access is needed. [spectra.dat](spectra.dat) is a resampled, cropped and column-matched derivative of the Fig. 1c and 3a data of O. S. Ojambati, R. Chikkaraddy, W. Deacon, M. Horton, D. Kos, V. Turek, U. Keyser and J. Baumberg, Cambridge Apollo [10.17863/CAM.35395](https://api.datacite.org/dois/10.17863/CAM.35395), CC BY 4.0. To reproduce data preparation, download the [upstream ZIP](https://api.repository.cam.ac.uk/server/api/core/bitstreams/8876b82f-c680-47f0-8223-4d715550535c/content) as `input.zip` and run `python3 verify.py input.zip` from a scratch directory. This verifies SHA-256, reports the solution maxima and writes the same table in that directory. Small numerical differences in nonlinear least squares can occur across library versions.

## References

- [Ojambati et al., original article, Figs. 1 and 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC6400948/)
- [Full article XML](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC6400948/fullTextXML)
- [Cambridge source data and license, DOI 10.17863/CAM.35395](https://api.datacite.org/dois/10.17863/CAM.35395)
- [Cambridge Fig. 1–4 source ZIP](https://api.repository.cam.ac.uk/server/api/core/bitstreams/8876b82f-c680-47f0-8223-4d715550535c/content)
- [Zhao et al., Plasmonic Purcell Effect in Organic Molecules](https://arxiv.org/abs/2005.05657)

Text and original data CC BY 4.0. Code Apache-2.0. Source materials remain under their respective terms.
