# PC-7810 · Street and population dimensions in Morocco and Spain

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-007810/) · **Full solution**

In 67 cities, common street and population box counts and a vertical correction yield large-city means .78475 and .74970. Matched large-city differences are smaller than the reported European .07 spread. The absolute comparison is sensitive to vertical resolution. The same-city street-length regressions are reported separately.

### Reproduction

Run `python3 verify.py` beside [boxes.csv](boxes.csv) with NumPy and SciPy for the complete statistical analysis, including matching, leave-one-city uncertainty and sensitivity checks. Column suffixes indicate box side in 100 m pixels. The prefixes are street, pop, and pop1 (at least one resident per source cell). The final five columns use pop1.

For the raw spatial reconstruction run `python3 verify.py --raw` in a clean, writable copy. [measure.py](measure.py) downloads the v3 network archives, indicators and GHS polygon archive, checks file digests, samples the two remote global rasters by HTTP range and regenerates the table. Allow a few GB of local work space, curl and GDAL with HTTPS support. Intermediate downloads, a GeoPackage and urban raster windows are cached in the current directory. A rerun can reuse these caches. Use a fresh directory for an independent pull.

The tested packages were NumPy 2.2.6, SciPy 1.15.3, pyproj 3.8.0, rasterio 1.5.2, pyogrio 0.13.0 and Shapely 2.2.0. The measured table's SHA-256 was `aef920d657b51d409b46fe6bab1d4f4bde819138f5e615bd98bbd0d3e102982e`.

Geodata credits to Geoff Boeing, OpenStreetMap contributors and the European Commission Joint Research Centre, GHSL. Original inputs retain their upstream terms.

[Proof](proof.md) · [Research record](log.md)

Text and data CC BY 4.0. Code, where present, Apache-2.0.
