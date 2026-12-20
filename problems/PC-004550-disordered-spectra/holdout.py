from analysis import np, Path, sys, features, resample, interval, TARGET
# Fit only affine responses vs mean r on H endpoints. Predict F at its
# observed mean r. Independent middle points test both interpolation and transfer.
def evaluate(L,E,F,T):
    rng=np.random.default_rng(1729+L)
    def sample(x):
        return resample(x[:,[0,3,4,6,7,8,9,10,11,12,13]],3000,rng)
    A,B=[sample(T[k]) for k in sorted(k for k in T if k.startswith('H_'+str(L)+'_'))]
    slope=(B-A)/(B[:,0:1]-A[:,0:1])
    M,N=sample(E),sample(F)
    print('L',L)
    for name,V in [('H',M),('F',N)]:
        resid=V-(A+(V[:,0:1]-A[:,0:1])*slope)
        print(name,'r,R8,inside H range',V[0,:2],A[0,0]>=V[0,0]>=B[0,0],
              'R8 residual',interval(resid[:,1]),'V8 residual',interval(resid[:,-1]))
        diff=resid[:,3:8]
        bound=np.max(abs(diff[0]))+np.quantile(np.max(abs(diff[1:]-diff[0]),axis=1),.95)
        print('CDF residuals',diff[0],'max upper band',bound)
    D=M-N-(M[:,0:1]-N[:,0:1])*slope
    print('uncorrected R8 H-F',interval(M[:,1]-N[:,1]),'adjusted',interval(D[:,1]),
          'R16',interval(D[:,2]),'C1',interval(D[:,-3]),'C8',interval(D[:,-2]),'V8',interval(D[:,-1]))
if '--raw' in sys.argv:
    U={f.stem:features(np.load(f)['E']) for f in sorted(Path('independent').glob('*.npz'))}
    assert len(U)==4
    np.savez_compressed('validation.npz',**U)
else:U=dict(np.load('validation.npz'))
T=dict(np.load('observations.npz'))
for L in [10,12]:
    E,F=[next(U[k] for k in U if k.startswith(m+'_'+str(L)+'_')) for m in 'HF']
    evaluate(L,E,F,T)
