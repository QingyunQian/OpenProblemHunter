#!/bin/bash
# Run from a fresh copy. Each replay gets a new directory.
set -eo pipefail
cd "$(dirname "$0")"
mkdir fresh
cp *.py *.inc env.sh fresh/
cd fresh
mkdir scratch logs
source env.sh
python3 -B parent.py
python3 -B cache.py
build parent.cpp -o parent
python3 -B spectrum.py
build spectrum.cpp -o spectrum
build cpu.cpp -o direct
build cache.cpp -lcusolver -lcublas -lcudart -o cache
build gpu.cpp -lcusolver -lcublas -lcudart -o gpu
for n in 8 10 16; do
 for m in 0 1 2; do ./direct "$n" "$m" $(((n-1+(m==2))/2)) 0 0.4 0.5 > "logs/b$n-$m"; done
done
export OMP_NUM_THREADS=12 MKL_NUM_THREADS=12
./parent 20 2 10 0 "${grid[@]}" > logs/p20
export OMP_NUM_THREADS=8 MKL_NUM_THREADS=8
./direct 18 1 5 0 "${grid[@]}" > logs/r18f05
export OMP_NUM_THREADS=7 MKL_NUM_THREADS=7
./direct 20 0 4 0 "${grid[@]}" > logs/phys20f04
export OMP_NUM_THREADS=16 MKL_NUM_THREADS=16
./cache prep 3 5 9 8 7 6
export OMP_NUM_THREADS=4 MKL_NUM_THREADS=4
./gpu 18 1 8 6 "${grid[@]}" > logs/r18f68
for f in 8 7 9 6 5; do
 for k in 0 1 2 3; do ./cache scan "$f" "$k" "$k" "${grid[@]}" > "logs/g20f${f}k${k}"; done
done
export OMP_NUM_THREADS=10 MKL_NUM_THREADS=10
for f in 10 9 8 7; do
 end=$f
 if [ "$f" = 7 ]; then end=0; fi
 ./spectrum 20 2 "$f" "$end" .30 .35 .40 > logs/spectrum$f
done
export OMP_NUM_THREADS=8 MKL_NUM_THREADS=8
./direct 20 0 4 0 0.31684 0.316939 > logs/ep04
export OMP_NUM_THREADS=4 MKL_NUM_THREADS=4
for f in 8 7 9 6 5; do
 ./cache scan "$f" 0 3 0.31684 0.316939 > "logs/ep$f"
done
python3 -BS ends.py
python3 -BS verify.py --write

