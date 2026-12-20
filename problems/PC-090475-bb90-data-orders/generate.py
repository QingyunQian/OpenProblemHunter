"""Make a proof obligation for each prime-order period, or the unrestricted CNF."""
import sys
from encoding import V,C,tr,local_constraints,one_repair,two_repairs,boundary_constraints

def normal(key,shift):
    tag,i,*args=key
    # Use the least cell in the first argument's orbit. Keep block/type.
    h=0
    orbit=[0]
    while (h:=tr(h,shift))!=0:
        orbit.append(h)
    t=min(orbit,key=lambda x:tr(i%45,x))
    if tag=='L':
        return tag,i-i%45+tr(i%45,t),*args
    dim={'b':1,'ord':2,'w':0,'p':1,'r':1,'degone':1,'el':1}[tag]
    return tag,tr(i,t),*(tr(a,t) for a in args[:dim]),*args[dim:]

def emit(shift):
    keys=[None]+[normal(k,shift) for k in V]
    ren={}
    def lit(l):
        return (1 if l>0 else -1)*ren.setdefault(keys[abs(l)],len(ren)+1)
    clauses=dict.fromkeys(tuple(map(lit,row)) for row in C)
    with open('case%d.cnf'%shift,'w') as out:
        print('p cnf',len(ren),len(clauses),file=out)
        for clause in clauses:print(*clause,0,file=out)
    print(shift,len(ren),len(clauses),flush=True)

if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    local_constraints()
    one_repair()
    boundary_constraints()
    two_repairs()
    for k in list(map(int,sys.argv[1:])) or [1,9,15,16,17]:
        if k<0 or k>=45:raise ValueError(k)
        emit(k)
