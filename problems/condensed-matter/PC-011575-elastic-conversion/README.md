# PC-11575 · A quantitative test of the elastic correction to boson-peak lengths

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-011575/)

The common-length hypothesis requires conversion factors falling to about 0.58 and 0.69 of their glass-transition values for glycerol and ortho-terphenyl. The published shear-disorder inversion and an independent diffraction test do not support that explanation. The relaxation proxy is highly sensitive to the temperature derivative of the relaxation time.

[Derivation and results](proof.md) · [Reproduction script](verify.py) · [Run output](check.txt) · [Research record](log.md)

## Reproduction

Run `python3 verify.py` with the Python standard library. Coordinates and calibration are in the script. For optional source verification, save the first four PDFs below as `compare.pdf`, `nov.pdf`, `voy.pdf`, `hong.pdf` in one directory and pass its path to `python3 verify.py DIRECTORY`. The script checks their SHA-256 digests. For visual inspection, use `pdftoppm -f 10 -l 10 -singlefile -scale-to 1330 -png compare.pdf compare`, `pdftoppm -f 80 -l 80 -singlefile -scale-to 1670 -png nov.pdf nov` and `pdftoppm -f 8 -l 8 -singlefile -scale-to 1480 -png voy.pdf voy`. The published images contain no new data generated here. The script operates on the transcribed marker positions.

## References

- [Fragiadakis, Casalini and Roland, Eqs. (3)–(5) and Fig. 3](https://arxiv.org/pdf/1109.0167)
- [Novikov, Dobrynina and Zaitseva, Yenisei Photonics 2024, printed pp. 78–79, Fig. 1](https://efir.sfu-kras.ru/downloads/abstracts-yeph-2024-t1.pdf)
- [Voylov et al., accepted manuscript, Fig. 2 and Table 1](https://link.aps.org/accepted/10.1103/PhysRevE.94.060603)
- [Hong, dissertation, chapter 6 and Table 6.1](https://etd.ohiolink.edu/acprod/odb_etd/ws/send_file/send?accession=akron1272292766&disposition=inline)
- [Schirmacher and Ruocco, Sec. II B](https://arxiv.org/pdf/2009.05970)
- [Novikov, J. Chem. Phys. 161, 054501, journal abstract](https://pubmed.ncbi.nlm.nih.gov/39087539/)

Text and original data CC BY 4.0. Code Apache-2.0. Source materials remain under their respective terms.
