# SPDX-License-Identifier: Apache-2.0
"""Stochastic dipole envelopes coupled to outgoing and returning Maxwell fields."""
import numpy as np
from scipy.constants import c, epsilon_0, e, hbar, physical_constants as pc
from atom import atom

Eh=pc["Hartree energy"][0]
bohr=pc["Bohr radius"][0]
gaps,mu,quantum,err=atom(6,False)
assert max(err)<6.e-5
omega=gaps*Eh/hbar
wave=omega/c
dipole=mu*e*bohr
# Axisymmetric positive-frequency field r E_theta^(+) for a unit matter source.
z,weights=np.polynomial.legendre.leggauss(16)
far=(wave**2*dipole/(4*np.pi*epsilon_0))[:,None]*np.sqrt(1-z*z)[None,:]
flux=2*epsilon_0*c*np.sum(far**2*(2*np.pi*weights),axis=1)
out=np.sqrt(flux/(hbar*omega))
# Independent regular retarded field at the atom, discarding the real frequency shift.
Eself=1j*wave**3*dipole/(6*np.pi*epsilon_0)
reaction=1j*dipole*Eself/hbar
assert np.allclose(-2*reaction,out**2,rtol=3.e-14)
assert np.allclose(out**2,quantum,rtol=5.e-8)
# Timestep units are fixed in seconds, not set from a target decay rate.
ns=1.e-9

def evolve(p0,rho,steps,duration=8.,strength=1.,delay=.5):
    # rho is complex amplitude reflectivity. Each port returns its full dipole mode.
    h=ns/steps
    dt=ns*duration
    count=round(dt/h)
    N=round(delay*steps)
    assert N>0 and np.isclose(N/steps,delay)
    s=np.sqrt(p0)+0j
    J=strength*out
    R=strength**2*reaction.sum().real
    spool=np.zeros((N,2),complex)
    in_transit=np.zeros(2)
    escaped=np.zeros(2)
    pop=np.zeros(2)
    high=0.
    # Independent phase factors cancel from this scalar loop.
    history=np.zeros((count+1,7))
    history[0,0]=p0
    for i in range(count):
        old=spool[i%N].copy()
        incoming=rho*old
        mid=(s-.5*h*(J@incoming))/(1-.5*h*R)
        signal=incoming+J*mid
        s=2*mid-s
        spool[i%N]=signal
        launched=h*abs(signal)**2
        received=h*abs(old)**2
        escaped+=(1-abs(rho)**2)*received
        in_transit+=launched-received
        pop+=launched-abs(rho)**2*received
        high=max(high,abs(abs(s)**2+pop.sum()-p0),
                 abs(gaps@(pop-escaped-in_transit)))
        history[i+1,:]=np.r_[abs(s)**2,pop,escaped,in_transit]
    assert high<2e-11
    assert np.min(history)>-2.e-11
    assert np.max(abs(history[:,1:3]-history[:,3:5]-history[:,5:]))<2.e-11
    assert np.max(abs(in_transit-h*(abs(spool)**2).sum(0)))<2.e-11
    t=np.arange(count+1)*h
    return t,history,high

def run():
    print("energies eV",gaps*Eh/e)
    print("Maxwell power per branch W",flux)
    print("Maxwell loss frequencies per second",out**2)
    print("quantum rates per second",quantum)
    print("relative Maxwell vs quantum total %.9g"%abs((out@out)/quantum.sum()-1))
    print("main line vs NIST %.9g"%abs(quantum[0]/1.7989e9-1))
    print("weak parameter Gamma/omega_min %.9g"%(quantum.sum()/omega.min()))
    for p0 in (1.,.5,.03,0.):
        t,hist,drift=evolve(p0,0.,1000)
        p=hist[:,0]
        exact=p0*np.exp(-t*quantum.sum())
        print("P0 %.3g max quantum error %.7g population-energy residual %.4g"%(p0,max(abs(p-exact)),drift))
        if p0==1:
            print("free after 1 ns",hist[1000,:3])
            print("free after 8 ns",hist[-1])
            emitted=gaps*hist[-1,1:3]*Eh/e
            print("emitted eV",emitted,"total %.10g"%sum(emitted))
            print("atomic residual eV above 1S %.10g"%(gaps[0]*Eh/e-sum(emitted)))
            # Average over 16 independent fourth roots of unity.
            phases=np.array([[u,v] for u in [1,1j,-1,-1j] for v in [1,1j,-1,-1j]])
            cloud=phases*out
            assert np.linalg.norm(cloud.mean(axis=0))<1.e-10
            assert np.allclose(cloud.conj().T@cloud/16,np.diag(out**2),atol=1.e-6)
        assert max(abs(p-exact))<2e-7
    for s in [1.,.5,.25]:
        t,y,_=evolve(1.,0.,500,2.,s)
        rate=-np.polyfit(t,np.log(y[:,0]),1)[0]
        print("coupling",s,"fit %.11g ratio %.10g"%(rate,rate/(s*s*quantum.sum())))
    rho=-.85
    results=[]
    for step in [250,500,1000,2000]:
        t,y,res=evolve(1.,rho,step)
        # Method of steps on first return (tau,2tau).
        tau=.5*ns
        dt=.25*ns
        g=out@out
        ref=abs(np.exp(-g*(tau+dt)/2)-rho*g*dt*np.exp(-g*dt/2))**2
        err=abs(ref-y[3*step//4,0]) if step%4==0 else None
        results.append(y[::step//2,0])
        print("delay",step,"P(.5,1,8ns)",y[[step//2,step,-1],0],
              "first return error",err,"drift %.4g"%res)
        assert y[step,0]>y[step//2,0]+.3
    print("half-ns grid refinement",np.max(abs(np.diff(results,axis=0)),axis=1))
    assert err<1.e-7
    t0,y0,_=evolve(1.,0.,2000)
    assert max(abs(y0[:1001,0]-y[:1001,0]))<1e-13
    rows=np.c_[t/ns,y0[:,0],y]
    np.savetxt("history.csv",rows[::10],delimiter=",",fmt="%.12g",
               header="time_ns,free_Pe,loop_Pe,loop_P1S,loop_P2S,escaped_UV,escaped_IR,transit_UV,transit_IR",comments="")
    print("OK")
if __name__=="__main__":
    run()
