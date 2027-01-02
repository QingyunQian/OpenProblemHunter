# A peroxide fragment model with a held-out four-component test

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Full answer to PC-1277](submission/solution.md) for a specified neighborhood of gauche HOOH. The atomic calculation is performed once for each element. New predictions use a spin-free molecular Fock matrix, isolated X2C shifts, two population contractions of isolated weak matrices and one bond-length correction. Five geometries set three coefficients. At twelve new geometries the mean absolute error is $4.033\times10^{-21} E_h$ against four-component Dirac–Coulomb HF in the stated basis. Some small changes are overestimated, as quantified in the paper.

## Replay

Tested with Python 3.12.3, PySCF 2.11.0, NumPy 2.4.3, SciPy 1.17.1 and h5py 3.16.0 on x86-64 Linux, one thread per calculation. Run in this directory. Use **a copy** if regenerating data, since those commands write the named output files.

The fast check reads [frozen inputs and predictions](frozen.json), reruns the atomic and RHF bonding calculations, and audits the [four-component results](transfer.log). This check requires no molecular Dirac SCF.

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B validate.py '6-31g*'
~~~

For full regeneration, use the following sequence. The development file called holdout.log retains its original working name. It was used during development of the radial correction. The only final test responses are in transfer.log.

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B paths.py '6-31g*' > paths_log
python3 -B fragment.py '6-31g*' 0,0,model 0,-0.35,model 0,0.35,model 1,0.15,model 0,0,base 0,0.35,base 0,-0.35,base 0,0.10,base 0,-0.10,base > pilot1.log
python3 -B fragment.py '6-31g*' 0,-0.05,base 0,0.05,base 0,-0.2,base 0,0.2,base 0,0,mirror 0,0.1,tight 1,-0.05,base 1,0.05,base 1,-0.15,base 1,0.15,base 0,-0.28,base 0,0.28,base > holdout.log
python3 -B screen.py '6-31g*'
python3 -B isotopes.py '6-31g*' fit
sha256sum frozen.json
python3 -B isotopes.py '6-31g*' test > transfer.log
sha256sum frozen.json
python3 -B validate.py '6-31g*'
python3 -B finite_field.py '6-31g*'
~~~

The two checksums on any run must agree with each other. Different linear algebra implementations can change the last digits of geometries, eigenvectors and electronic energies. The archive provides the actual input coordinates. The hash in the [work record](trace/session.md) identifies this run.

- [Atomic model and molecular reference](fragment.py), [population projections](screen.py), [normal coordinates](paths.py), [transfer design](isotopes.py)
- [Model audit](validate.py), [diagnostics](diagnostics.txt), [independent finite-field check](finite_field.py), [recorded outputs](check_output.txt)
- [Development log](log.md), [timestamped tool events](trace/session.md)

There is no claim of basis-set completeness, correlation accuracy or isotope-dependent electroweak charges. Mass labels specify alternative displacement directions only.
