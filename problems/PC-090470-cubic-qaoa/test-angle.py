import math,random,subprocess,sys
from girth5 import DATA
from optangle import tree
random.seed(62123)
angles=[[2*math.atan(p/q)for p,q in DATA]]+[[random.uniform(-3.2,3.2)for i in range(6)]for _ in range(60)]
z=subprocess.check_output([sys.argv[1] if len(sys.argv)>1 else './checkangle'],input=''.join(' '.join(map(str,v))+'\n'for v in angles),text=True).splitlines()
print(z[0])
diff=max(abs(float(s.split()[-1])-tree(v))for s,v in zip(z,angles))
print('largest difference',diff)
assert diff<1e-12
assert len(z)==len(angles)
