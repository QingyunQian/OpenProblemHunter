# PC-2185 · London commuting across two censuses

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-002185/) · **Full solution**

The estimated distance exponent declined by **0.1331** from 2001 to 2011 (paired geographic block jackknife SE 0.0380). A second fit conditioning out every time-invariant directed pair gives a change of −0.0944 (SE 0.0342). This is a two-date result for commuting. It cannot assign causality to communications technology.

Run [verify.py](verify.py) in a writable directory with Python 3, NumPy, SciPy and curl. It fetches three public files when missing, checks their SHA-256 digests and reproduces all estimates. Set OPENBLAS_NUM_THREADS, MKL_NUM_THREADS and OMP_NUM_THREADS to 1. The four fit columns give 2001, 2011, difference and pair-adjusted difference. The source files retain their respective original terms.

[ONS 2001 metadata](https://data.london.gov.uk/dataset/borough-commuting-patterns-census-2001-2npwx) · [SWS103 CSV](https://data.london.gov.uk/download/2npwx/4cef117c-e259-4066-a580-46a45f219368/commuting-patterns-borough.csv) · [ONS 2011 metadata](https://data.london.gov.uk/dataset/place-of-residence-by-place-of-work-local-authority-29jjq) · [WU01UK XLSX](https://data.london.gov.uk/download/29jjq/04761f51-f805-4153-8570-b559a745c960/place-residence-place-work-local-authorities-uk-2011.xlsx) · [Fixed polygons](https://raw.githubusercontent.com/radoi90/housequest-data/master/london_boroughs.geojson) · [ONS Internet access, Table 14](https://www.ons.gov.uk/peoplepopulationandcommunity/householdcharacteristics/homeinternetandsocialmediausage/bulletins/internetaccesshouseholdsandindividuals/2013-08-08/pdf) · [Urban scaling review](https://arxiv.org/abs/2111.08365) · [Doubly constrained commuting](https://research.vu.nl/ws/portalfiles/portal/2471015/exponentialorpowerdistancedecay.pdf) · [GLA commuting analysis](https://www.london.gov.uk/file/325136/download?token=31zBxfiN)

[Proof](proof.md) · [Research record](log.md)

Text and data CC BY 4.0. Code, where present, Apache-2.0.
