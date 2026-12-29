"""Species-resolved injection kernel and conservative deposition, standard library."""
from collections import defaultdict
from math import pi,isclose
from dataclasses import dataclass

@dataclass(frozen=True)
class Mark:
    weight:float       # probability per entering upstream particle
    lag:float          # physical delay in clock units
    dx:float           # signed displacement in lengths
    energy:float       # energy in the cohort bulk frame

def measure(histories,cut,successful=False):
    """Histories: (weight,[(age, position, energy), ...]); complete upstream cohort."""
    out=[]
    total=sum(w for w,_ in histories)
    assert total>0
    for w,path in histories:
        assert w>=0 and path[0][2]<cut
        if successful and path[-1][2]<cut:
            continue
        for (t,x,e),(v,y,f) in zip(path,path[1:]):
            assert v>t
            if e<cut<=f:
                r=(cut-e)/(f-e)
                out.append(Mark(w/total,t+r*(v-t),x+r*(y-x)-path[0][1],cut))
                break
    assert sum(j.weight for j in out)<=1+1.e-12
    return out

def pic_row(bg,lx,ly,vout=.5,Tex=.05):
    """Reduced Zhang et al. weak-guide example, mi VA^2 for energy, di for length."""
    if not (0<bg<.5 and ly>.1*pi*bg*lx):
        return None
    return {'e':[Mark(.2,0.,0.,4*Tex)],'i':[Mark(.2,0.,0.,2*vout**2)]}

def source(faces,kernel,available):
    """faces contain (id, area, dt, inflow, upstream fresh ion-pair density, x, t)."""
    seen=set()
    packets=[]
    for tag,area,dt,vin,n,x,t in faces:
        assert tag not in seen
        seen.add(tag)
        fresh=area*dt*max(0.,vin)*n
        for species,marks in kernel.items():
            assert sum(z.weight for z in marks)<=1+1.e-12
            for z in marks:
                assert min(z.weight,z.lag,z.energy)>=0
                packets.append((species,fresh*z.weight,z.energy,t+z.lag,x+z.dx))
    requested=sum(n*e for _,n,e,_,_ in packets)
    assert available>=0
    cap=min(1.,available/requested) if requested else 1.
    return [(s,n*cap,e,t,x) for s,n,e,t,x in packets],cap

def deposit(packets,dx,dt):
    """Cell and time bin containing a point. Keys are species, time bin, cell and energy."""
    out=defaultdict(float)
    for s,n,e,t,x in packets:
        out[s,int(t//dt),int(x//dx),e]+=n/(dx*dt)
    return out

def totals(packets):
    return {s:(sum(a for b,a,e,t,x in packets if b==s),
               sum(a*e for b,a,e,t,x in packets if b==s)) for s in ['e','i']}

# Unit-test paths with repeat crossings and delayed, spatially displaced entry.
# These are constructed test inputs, not PIC observations.
paths=[(2.,[(0,0,0),(1,2,.4),(2,3,0),(3,4,.6)]),
       (1.,[(0,0,0),(1,1,.4),(2,2,.1),(3,3,.1)]),
       (2.,[(0,0,0),(1,1,.01),(2,2,.02),(3,3,.03)])]
K={s:measure(paths,u) for s,u in [('e',.2),('i',.5)]}
print('test first crossings',K)
success=measure(paths,.2,successful=True)
assert len(success)==1 and isclose(success[0].weight,.4)
assert len(K['e'])==2 and len(K['i'])==1
assert K['e'][0].lag==.5 and K['e'][0].dx==1
faces=[('top',125,.5,.1,8,1.,0.),('bottom',125,.5,.1,8,1.,0.)]
p,cap=source(faces,K,100.)
assert cap==1. and totals(p)=={'e':(60.,12.),'i':(40.,20.)}
print('test asymmetric species numbers and energies',totals(p))
for dx,dt in [(1.,1.),(.5,.25),(.125,.125)]:
    rows=deposit(p,dx,dt)
    assert isclose(sum(rows.values())*dx*dt,100.)
    assert isclose(sum(key[-1]*qty for key,qty in rows.items())*dx*dt,32.)
    print('mesh',dx,dt,'occupied entries',len(rows),'integrated number,energy',100,32)
row=pic_row(.2,300,25)
assert pic_row(.2,300,6.25) is None
print('kink length',.1*pi*.2*300,'row',row)
for budget in (50.,7.):
    p,cap=source(faces,row,budget)
    print('PIC shoulder example, available, admitted fraction, totals',budget,cap,totals(p))
    assert isclose(sum(n*e for _,n,e,_,_ in p),min(budget,14.))
    for s in ('e','i'):
        assert isclose(totals(p)[s][0],20*cap)
# Split each face into 10 disjoint equal-measure patches and halve the step.
pieces=[((tag,j,l),a/10,d/2,v,n,x,t+l*d/2)
        for tag,a,d,v,n,x,t in faces for j in range(10) for l in range(2)]
p,_=source(pieces,row,50.)
for s,(N,E) in totals(p).items():
    assert isclose(N,20) and isclose(E,4 if s=='e' else 10)
print('face and time subdivision totals',totals(p))
