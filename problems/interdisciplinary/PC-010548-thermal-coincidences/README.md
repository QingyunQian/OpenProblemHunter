# PC-10548 · Four-cell sensitivity of radiation, temperature and dryness coincidences near Los Angeles

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-010548/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14259#issuecomment-8210792287) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/fbe7843d1a21fff9c5857d8665e4955250ff8052/problems/interdisciplinary/PC-010548-thermal-coincidences)

**Partial result.** Across four nearby OLR cells the equal-marginal radiation–dryness coincidence counts are 15, 36, 37 and 22. Fixed-threshold joint/product ratios range from 0.681 to 1.680. Radiation–temperature exceeds its product benchmark at every site.

Partial regional false-alarm comparison of three observables only. The apparent radiation–dryness deficit is grid dependent. No independence verdict for ionospheric or ground electromagnetic monitors or earthquake prediction skill follows.

The new four-cell calculation holds the station, date mask, event exclusions and calibration algorithm fixed, changing only the satellite series. The reference column is checked against the archived panel.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Python 3.11+ with h5py, NumPy and SciPy. Run python3 -B sites.py olr.nc with the [NOAA daily OLR file](https://downloads.psl.noaa.gov/Datasets/interp_OLR/olr.day.mean.nc) and supplied panel.csv. Compare its digest and all rows in [sites.txt](sites.txt). The earlier prepare.py describes the station and catalog join. The historical solver outputs and pass messages belong to the earlier version. Where they differ, this revision supersedes their interpretations.

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-010548/)

[NOAA PSL interpolated OLR](https://psl.noaa.gov/data/gridded/data.interp_OLR.html) · [Daily OLR file](https://downloads.psl.noaa.gov/Datasets/interp_OLR/olr.day.mean.nc) · [NOAA GSOD documentation](https://www.ncei.noaa.gov/access/metadata/landing-page/bin/iso?id=gov.noaa.ncdc%3AC00516) · [LAX station file, 1981 example](https://www.ncei.noaa.gov/data/global-summary-of-the-day/access/1981/72295023174.csv) · [USGS catalogue API](https://earthquake.usgs.gov/fdsnws/event/1/) · [Catalogue query](https://earthquake.usgs.gov/fdsnws/event/1/query?format=csv&starttime=1981-01-01&endtime=2020-01-09&minlatitude=31.25&maxlatitude=36.25&minlongitude=-121.25&maxlongitude=-116.25&minmagnitude=5&eventtype=earthquake) · [GFZ Kp data](https://kp.gfz.de/en/data) · [GFZ source file](https://kp.gfz.de/app/files/Kp_ap_Ap_SN_F107_since_1932.txt) · [Matzka et al.](https://doi.org/10.1029/2020SW002641) · [Regional atmospheric study](https://nhess.copernicus.org/articles/13/27/2013/) · [Infrared anomaly analysis](https://www.mdpi.com/2072-4292/16/9/1542) · [Fidani](https://www.frontiersin.org/journals/earth-science/articles/10.3389/feart.2021.673105/full)

Text and data CC BY 4.0. Code Apache-2.0.
