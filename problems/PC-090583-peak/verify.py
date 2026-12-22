"""Generate the schedule, optionally test via the pinned proposal checker."""
import argparse
import json
import runpy

def build(w):
    if w<6:
        raise ValueError(w)
    m=(w+5)//6
    s,f,b,d=range(w,w+4)
    ops=[['RZ',s]]
    i=0
    def data(wire,count):
        nonlocal i
        for _ in range(min(w-1-i,count)):
            ops.append(['CX',i,wire])
            i+=1
    def flag(a):
        ops.extend([['RX',a],['CX',a,s]])
    def close(a):
        ops.extend([['CX',a,s],['MX',a]])
    data(s,1)
    flag(f)
    flag(b)
    data(f,1)
    data(b,1)
    data(s,2)
    for _ in range(m-1):
        flag(d)
        data(s,2)
        close(f)
        f,d=d,f
        data(f,2)
        data(s,2)
    close(f)
    close(b)
    assert i==w-1
    ops.extend([['CX',i,s],['MZ',s]])
    return dict(w=w,ancillas=3 if m==1 else 4,ops=ops,syndrome=m+1)

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('weights',type=int,nargs='+')
    ap.add_argument('--checker')
    a=ap.parse_args()
    if a.checker:
        check=runpy.run_path(a.checker)['verify_flag_circuit']
        for w in a.weights:
            circuit=build(w)
            print(w,check(w,2,circuit['ancillas'],circuit['ops'],circuit['syndrome']))
    else:
        assert len(a.weights)==1
        print(json.dumps(build(a.weights[0])))
