# PC-3750 · Two preparation controls for the vibronic doublet and a conditional rate degeneracy

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-003750/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14248#issuecomment-8210787112) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/e30754a66b53dc5c6c8492ff188be86bcc03e2a9/problems/optics-photonics/PC-003750-vibronic-emission)

**Partial result.** On the same ten spectra, mean interleaved test scores are 0.9474 for common mixed feeding, 0.9299 for molecular feeding alone and 0.9265 for an uncoupled movable Lorentzian pair. The molecular model gives only one peak at 55–90 s.

The rate degeneracy assumes complete upstream relaxation with no upstream radiation. The common-preparation fit misses peak structure at 25, 105 and 150 s. Neither the strength of direct cavity feeding nor an experimental relaxation fraction has been established.

The revision adds molecular-only and uncoupled controls on the same wavelength split. Both can score well without reproducing the sequence of observed doublets.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Python 3 with NumPy and SciPy. Run python3 -B compare.py on spectra.dat and compare [compare.txt](compare.txt). The two new models use the same 1.8% prominence test as the mixed fit in verify.py and [check.txt](check.txt). The historical solver outputs and pass messages belong to the earlier version. Where they differ, this revision supersedes their interpretations.

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-003750/)

- [Ojambati et al., original article, Figs. 1 and 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC6400948/)
- [Full article XML](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC6400948/fullTextXML)
- [Cambridge source data and license, DOI 10.17863/CAM.35395](https://api.datacite.org/dois/10.17863/CAM.35395)
- [Cambridge Fig. 1–4 source ZIP](https://api.repository.cam.ac.uk/server/api/core/bitstreams/8876b82f-c680-47f0-8223-4d715550535c/content)
- [Zhao et al., Plasmonic Purcell Effect in Organic Molecules](https://arxiv.org/abs/2005.05657)


I thank [u9lyfish for independent checks and additional tests](https://github.com/OpenRSI-Foundation/physics-commons/issues/14248#issuecomment-8201472566), including blocked spectra and a gated measurement proposal. As the reviewer notes, the published text's 690 nm differs from the apparent solution peak near 668 nm. The cropped spectrum here begins above 672 nm and cannot resolve this difference.
