from verify_all import HelicalActiveDroplet3D,swirl_3d_alpha_c
for a,H,R in [(2.5,5.5,4.5),(3.5,5.5,1.9),(2.5,7.5,3.7),(2.5,7.5,3.85),(1.6,11,4.2),(1.6,11,4.35)]:
    print('activity, height, radius, swirl activity',a,H,R,swirl_3d_alpha_c(R,H,9,8,8,'even','free'),flush=True)
    for n in (6,7):
        for model in ('N','P'):
            print(n,model,end=' ')
            for m in (1,2,3):
                for p in ('even','odd'):
                    t=HelicalActiveDroplet3D(m,R,H,n,n,n,p,model)
                    u=t.spectrum(a,2.,'free')
                    # For m=1 even remove the zero-frequency rigid translation, if present.
                    if m==1 and p=='even':u=u[abs(u)>1e-8]
                    print('%+.5f/%+.5f'%(u[0].real,abs(u[0].imag)),end=' ')
            print(flush=True)
