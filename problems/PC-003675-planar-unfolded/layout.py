"""Generate one clocked round. Python 3.12. All two-qubit gates are directed CNOT."""
from itertools import combinations, product
import json
from collections import Counter,defaultdict

def gray(j):
    return j^(j>>1)

grid = {gray(a)+8*gray(b):(a,b) for a in range(8) for b in range(16)}
def basis():
    candidates = []
    for dirs in combinations([1<<j for j in range(7)],3):
        for base in range(128):
            if base&sum(dirs): continue
            cube = sorted(base+sum(x*y for x,y in zip(bits,dirs))
                          for bits in product([0,1],repeat=3))
            a,b = zip(*(grid[t] for t in cube))
            dx,dy = max(a)-min(a),max(b)-min(b)
            candidates.append((0 in cube,dx+dy,max(dx,dy),cube))
    rows = {}
    chosen = []
    for _,_,_,cube in sorted(candidates):
        z = sum(1<<t for t in cube)
        while z:
            j = z.bit_length()-1
            if j in rows:
                z ^= rows[j]
            else:
                rows[j] = z
                chosen.append(cube)
                break
    assert len(chosen)==99 and sum(0 in c for c in chosen)==1
    return chosen

def make():
    cubes = basis()
    data,checks = {},[]
    for i in range(3):
        ids = []
        for j in range(21):
            key = "o%d.%d"%(i,j)
            data[key] = (16*(j//3)+2*(j%3),-2*i)
            ids.append(key)
        checks.extend([a,b] for a,b in zip(ids,ids[1:]))
    for g in range(7):
        for t in range(1,128):
            a,b = grid[t]
            data["d%d.%d"%(g,t)] = (16*g+2*a,2+2*b)
        for cube in cubes:
            row = ["d%d.%d"%(g,t) for t in cube if t]
            if 0 in cube:
                row += ["o%d.%d"%(i,3*g) for i in range(3) if (g+1)>>i&1]
            checks.append(row)
    return data,checks

def route(row):
    # Snake through addressed positions. Park over each data wire at y+1.
    by = defaultdict(list)
    for x,y in row:
        by[y+1].append(x)
    path = []
    def walk(x,y):
        if path:
            a,b = path[-1]
            assert a==x or b==y
            while a!=x or b!=y:
                a += (x>a)-(x<a)
                b += (y>b)-(y<b)
                path.append((a,b))
        else:
            path.append((x,y))
    for i,y in enumerate(sorted(by)):
        order = sorted(by[y],reverse=bool(i%2))
        if i:
            a,b = path[-1]
            walk(a+1,b)
            walk(a+1,y)
        for x in order:
            walk(x,y)
    targets = {(x,y+1):(x,y) for x,y in row}
    ops = [['+',path[0]]]
    for j,u in enumerate(path):
        if j:
            t = path[j-1]
            ops.extend([['0',u],['C',t,u],['C',u,t]])
        if u in targets:
            ops.append(['C',u,targets.pop(u)])
    assert not targets
    ops.append(['X',path[-1]])
    return ops

def compile_round():
    data,checks = make()
    packets = []
    for row in checks:
        ops = route([data[j] for j in row])
        packets.append((len(ops),row,ops))
    # Greedy assignment. Different checks can share sites at different times.
    used = defaultdict(set)
    ans = []
    for dur,row,ops in sorted(packets,reverse=True):
        slots = [(j,p) for j,op in enumerate(ops) for p in op[1:]]
        slots += [(j,ops[j+1][1]) for j,op in enumerate(ops) if op[0]=='0']
        start = 0
        while True:
            for j,p in slots:
                if start+j in used[p]:
                    start += 1
                    break
            else:
                break
        for j,p in slots:
            used[p].add(start+j)
        ans.append([start,row,ops])
    return dict(data=data,checks=ans)

if __name__=='__main__':
    circuit = compile_round()
    with open('round.json','w') as f:
        json.dump(circuit,f,separators=(',',':'),sort_keys=True)
        f.write('\n')
