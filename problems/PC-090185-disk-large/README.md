# PC-90185 · Four lower disk energies and a boundary population theorem

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

For each size the file contains distinct points strictly inside the unit disk. The last column is the listed record minus the **upper endpoint** from the proposal checker. The [problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90185) requires a difference greater than 0.0001. Each of these four files passes independently. The results give feasible upper bounds. Global minimality remains unknown.

| Point file | Listed record | Certified energy at most | Improvement at least |
|---|---:|---:|---:|
| [6250](submission/n6250.txt) | 29913783.483454 | 29913783.460330124 | 0.023123876 |
| [7500](submission/n7500.txt) | 43171210.854511 | 43171210.406735433 | 0.447775567 |
| [8750](submission/n8750.txt) | 58861831.162347 | 58861830.121693641 | 1.040653359 |
| [10000](submission/n10000.txt) | 76987192.969070 | 76987192.781797998 | 0.187272002 |

## The boundary population

A separate [theorem and proof](boundary.md) establish that the number of points **exactly on the circle** is $\Theta(N^{2/3})$ for every global minimizer in the disk, even under the weaker condition of stability against any single replacement. This proves the order predicted by the continuum argument in [Amore and Zarate](https://arxiv.org/pdf/2307.15683). For all $N\ge2$ the count is less than $5(N-1)^{2/3}$. The force carried by the contacts, normalized to mass one, tends to uniform measure. For the Riesz interaction $r^{-s}$ in a $d$-dimensional ball, $d\ge2$ and $d-2<s<d$, the count exponent becomes $2(d-1)/(d+s)$. We do not determine the leading coefficient. The proof is independent of the four upper bounds.

## Verify the files

Run from this directory. The [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/1968) links to the [pinned checker and converter](https://github.com/sultan11th/thomson-disk/tree/be5c7db4acf8c13339f306a10acf514fc329f7e7). The checker needs NumPy. The independent verifier uses the Python standard library.

~~~sh
sha256sum -c SHA256SUMS
python3 -IS test_boundary.py
python3 -IS exact.py submission/n{6250,7500,8750,10000}.txt
git clone https://github.com/sultan11th/thomson-disk.git checker
git -C checker checkout --detach be5c7db4acf8c13339f306a10acf514fc329f7e7
python3 -IS combine.py > configurations.json
python3 -I checker/check_disk.py --workers 1 configurations.json
~~~

The commands use Bash. The optional rational tests check algebra used in the proof on a finite set of parameters. They cannot verify the general theorem. [Checker output](check_output.txt) includes the JSON verdict. The four files can also be passed individually. The JSON conversion preserves the printed digits as strings.

### Independent proof on the decimal coordinates

Let $S=10^{17}$ and $B=10^{18}$. Read the two coordinates of each point as integers $(a_i,b_i)$ divided by $S$. [The integer verifier](exact.py) checks the count, distinctness and $a_i^2+b_i^2<S^2$ exactly. Its reported slack is the smallest positive difference between the two sides, in units of $1/S^2$.

For each unordered pair let $d=(a_i-a_j)^2+(b_i-b_j)^2$. The scaled contribution is $BS/\sqrt d$. The largest integer $q$ whose square is at most $\lfloor(BS)^2/d\rfloor$ is exactly the floor of that scaled contribution. Therefore the sum $F$ of these integer square roots gives

$$F/B \le E < (F+N(N-1)/2)/B.$$

The strict upper bound is compared to the record minus $10^{-4}$ using integer arithmetic. All four [integer intervals](integer-output.txt) are contained in the corresponding checker intervals. The submitted points require no projection.

## How the four configurations were found

Start from the four published certificates attributed below. The [earlier 700-charge search](https://github.com/OpenRSI-Foundation/physics-commons/issues/2267) explored edge rotations and shell transfers. Here the search ranks interior Delaunay edges by the ratio of the opposite diagonal length to the current edge length, with a correction for the four vertex degrees. It tries displacements along and across the edge. For the first three sizes the successful move turned the pair of endpoints onto a perpendicular axis and separated the opposite vertices. For 10000 a localized shear of the 35 nearest points succeeded.

Each relaxation uses L-BFGS with separate coordinates for interior points and angles for boundary points. Moving points interact directly with each other and a stationary neighboring set. More distant points enter through a quadratic Taylor expansion of their potential about each starting position. The diagonal terms in the inner loop add a constant of one half per moving point and cancel in differences. The approximate energies only rank candidates. The checks above sum over **all pairs** from scratch.

| N | Zero-based certificate indices, excluding comments | Move type | Moving points at successive stages |
|---:|---|---:|---|
| 6250 | 3867, 3993, 4125, 3646 | 3 | 104, 265, 590, 940 |
| 7500 | 2038, 2047, 2168, 2261 | 3 | 104, 265, 590, 940 |
| 8750 | 4007, 3847, 3818, 4319 | 3 | 104, 265, 590, 940 |
| 10000 | 7895, 4402, 8600, 4389 | 2 | 170, 315, 680, 1240 |

The table above describes the first stage. The next two patches have 1610 and 2380 moving points. For 6250, 7500 and 8750 the final operation is a relaxation in which every point can move. At 10000 we found a second rearrangement near the opposite side of the disk using indices 6824, 6816, 6832, 6815 and type 3. We applied this to the first-stage solution, separately expanding to 2340 moving points. We added its displacements to the 2380-point result, normalized the wall radii and relaxed all 10000 charges. The single-patch full run was also measured and discarded. The contraction and export are repeated after this last stage.

### Replay the selected search paths

The [work log](log.md) and [timestamped computation records](trace/README.md) cover the wider search. For a shorter replay, start after the checkout above. Use a new scratch directory and keep the submitted files intact.

~~~sh
mkdir scratch
cp search/*.py search/*.cpp search/finish.sh scratch/
cd scratch
curl -fL 'https://zenodo.org/records/24693035/files/data_records.zip?download=1' -o data_records.zip
echo '7e31e93bb7a8eaad07ca7a67a2334136  data_records.zip' | md5sum -c -
for n in 6250 7500 8750 10000
do
  unzip -p data_records.zip "records/thomson_disk/disk_N${n}.cert.txt" > "input$n.txt"
  python3 -IS ../checker/from_cert.py "input$n.txt" > "p$n.txt"
done
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
g++ -std=c++17 -O3 -ffast-math -fopenmp-simd -march=native -mprefer-vector-width=512 -shared -fPIC patch.cpp -o patch.so
bash finish.sh
sha256sum -c ../trace/initial.sha256
for n in 6250 7500 8750 10000
do
  cmp "final/n$n.txt" "../submission/n$n.txt"
done
~~~

All four final files and their first-stage inputs replayed byte for byte with GCC 13.3.0, Python 3.12.3, NumPy 2.4.3 and SciPy 1.17.1. The independent [final replay log](trace/expanded-replay.txt) gives the comparisons for the submitted files. Different platforms or compiler flags can change the floating-point search. Certification is independent of replay.

## Attribution and licenses

The starting points were Guéorgui Maissouradze's disk certificates in [Linearly stable free-fall periodic orbits in the planar three-body problem, and new lowest-energy configurations for the Thomson problem in a disk (preprints, data and code), v3](https://doi.org/10.5281/zenodo.24693035), licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The four files here adapt those data by local displacement, relaxation, a small uniform contraction and decimal export. Text and data are distributed under CC BY 4.0. Original code is distributed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). External checker and conversion tools remain in their own repository.
