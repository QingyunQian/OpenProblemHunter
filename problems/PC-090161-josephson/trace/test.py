from fit import *
import ast
def test(chosen,C=1.0855/1.5):
 f=m2-C*m1; g=(2*x*(1-T)*(2*T-C))[1:].sum(0)
 for h,nodes,ks,q,t,d,s in chosen:
  nodes=np.array(nodes);ks=np.array(ks)
  b0,c=calc(nodes,ks,q,t,h)
  f+=s*(np.minimum(d,ks[:,None]*T[nodes//2]).sum(0)-np.minimum(d,c*np.maximum(0,(a-h)/(a+h)-b0)**2))
  for n,k in zip(nodes,ks):
   g+=s*np.where(T[n//2]*k<=d,k*2*x[n//2]*(1-T[n//2]),0)
 print('f',f.max(),a[f.argmax()],'g',g.max(),a[g.argmax()])
 for v in [f,g]:
  print(' '.join('%.3f/%.6g'%(a[j],v[j]) for j in find_peaks(v)[0] if v[j]> (-.00025 if v is f else -.006)))
if __name__=='__main__':
 for j in [1,3]:
  try:test(ast.literal_eval(open(f'rows{j}.txt').read()))
  except FileNotFoundError:pass
