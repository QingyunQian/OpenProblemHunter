from collections import Counter
def rotate(x,s):
    return ((x << s)|(x >> (17-s))) & ((1 << 17)-1)
def rep(m):
    return min(rotate(m,s) for s in range(17))
def coverage():
    masks=[m for m in range(1<<17) if m.bit_count()==4 and m==rep(m)]
    subsets={m:Counter(rep(m^(1<<j)) for j in range(17) if (m>>j)&1) for m in masks}
    marked=Counter()
    selected=[]
    for m in masks:
        if all(marked[h]+n<=6 for h,n in subsets[m].items()):
            marked.update(subsets[m])
        else:selected.append(m)
    print(len(selected))
    print(*selected)
if __name__=="__main__":coverage()
