#!/usr/bin/env bash
set -euo pipefail
src=$(cd "$(dirname "$0")" && pwd)
build=$(mktemp -d)
cd "$build"
export OMP_NUM_THREADS=$(printenv OMP_NUM_THREADS || echo 4)
cxx=$(printenv CXX || echo g++)
base=https://raw.githubusercontent.com/AWillsQuantum/magic-state-distillation-classification/8f618400d072d15669abc53e82ea905aefdf43e1/code/native
curl -fsSL "$base/auxiliary/affine_support_graph.cpp" -o aff.cpp
curl -fsSL "$base/vendor/bliss-0.77.zip" -o bliss.zip
sha256sum -c <<'EOF'
0be04c9a20775ac288122149b370cb7e76707dc686a7f195d98df65121e788dd  aff.cpp
acc8b98034f30fad24c897f365abd866c13d9f1bb207e398d0caf136875972a4  bliss.zip
EOF
python3 -m zipfile -e bliss.zip .
mkdir -p inc/bliss
cp bliss-0.77/src/*.hh inc/bliss/
# The graph tool uses the same compilation defines as the upstream build.
gmp=$(printenv GMP_LIB || echo -lgmp)
"$cxx" -O3 -std=c++20 -DNDEBUG -DBLISS_USE_GMP -Iinc aff.cpp \
  bliss-0.77/src/{abstractgraph,bliss_C,defs,digraph,graph,orbit,partition,uintseqhash,utils}.cc \
  "$gmp" -pthread -o graph
python3 -B "$src/catalog.py" "$src/cubics.txt" ./graph
python3 -B "$src/positive.py"
for p in spaces lift; do
    "$cxx" -std=c++17 -Wall -O3 -march=native -fopenmp "$src/$p.cpp" -o "$p"
done
./spaces 8 <positive
./spaces 9 <jobs
./spaces 7 <jobs
./spaces 6 <jobs >six
./lift <six
echo 'All checks passed.'
