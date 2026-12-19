export MK=/opt/intel/oneapi/mkl/latest
export CU=/usr/local/cuda
export LD_LIBRARY_PATH=$MK/lib/intel64:/opt/intel/oneapi/compiler/latest/linux/compiler/lib/intel64_lin:$CU/lib64:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 OMP_WAIT_POLICY=PASSIVE
build(){ g++ -march=native -std=c++17 -O3 -fopenmp -I$MK/include -I$CU/include "$@" -L$MK/lib/intel64 -L$CU/lib64 -lmkl_intel_lp64 -lmkl_gnu_thread -lmkl_core -lpthread -lm -ldl; }
grid=(0.30 0.35 0.40 0.45 0.50 0.55 0.60 0.65 0.70 0.75 0.80 0.85 0.90 0.95 1.00)
