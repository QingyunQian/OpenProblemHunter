import numpy as np
p=np.array([[[240,252],[286,264],[346,275],[435,292],
             [328,276],[409,291],[481,322],[617,342],
             [482,321],[574,329],[749,370],[829,420]],
            [[239,446],[282,473],[321,455],[424,443],
             [313,441],[379,427],[423,442],[588,483],
             [456,422],[487,408],[686,393],[670,520]],
            [[245,105],[296,118],[355,119],[423,242],
             [359,143],[465,201],[555,190],[690,252],
             [523,230],[644,281],[797,334],[890,286]]])
b=(p[:,:,0]-241)/215.7+1.
y=(221-p[:,:,1])/130.
dc=1.686
H=.6774
om=.3089
f=.0486
mass=np.tile(1e13*np.geomspace(.7,8.,9)[1::2],3)
fcoords=np.array([[434,405,363,289],[233,238,197,180],[590,538,475,380]])
phi=(497-fcoords)/31.8
bref=(np.array([283,375,498,632])-145)/264.5+1.

# Rounded transfer values from check.txt. No Boltzmann calculation here.
r=np.tile([-.377,-.372,-.366,-.359],3)
d=np.repeat([1.,.771,.609],4)
w=np.tile([.767,.707,.649,.592],3)
gap=phi-phi[0]
observed=y-y[0]
u=lambda z:np.sqrt(1+dc*(z-1))
alt=(gap*u(bref)).mean(1)[:,None]/u(b[0])*r/2
main=np.array([0.,9.821,-7.514])[:,None]*d*w*r/2
for label,guess in [('no transfer',0.*main),('DW',main),('rarity',alt)]:
    mse=((guess-observed)**2).mean(1)
    print(label,'rms',np.sqrt(mse),'combined tail rms',np.sqrt(mse[1:].mean()))
    if label=='DW':np.testing.assert_allclose(np.sqrt(mse),[0,.227,.268],atol=.003)
    if label=='rarity':np.testing.assert_allclose(np.sqrt(mse),[0,.233,.259],atol=.003)
