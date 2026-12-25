# SPDX-License-Identifier: Apache-2.0
"""Optional higher-spin check of two oscillatory branches, without fitting."""
from pathlib import Path
import sys,os
for t in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[t]='1'
sys.path.insert(0,str(Path(__file__).resolve().parent))
from check import arnoldi,parameters,np
om,params=parameters()
for n in [160]:
 for (name,g),nu in zip(params[:2],(.5,1/np.sqrt(5))):
  a,w,r,e,d,s=arnoldi(n,g,om,name)
  assert e<1e-6 and d<1e-6
  print(n,name,'visible modulus, cycles, weight, largest subunit modulus, N log|lambda|, N phase correction, N log|lambda_2|')
  print('%.8f %.8f %.7f %.8f %.6f %.6f %.6f'%(a,w,r,s,n*np.log(a),n*2*np.pi*(w-nu),n*np.log(s)),flush=True)
