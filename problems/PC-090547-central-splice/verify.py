from counts import size,excess
from sweep import circuit
def check(n):
    goal={(1<<a) ^ (1<<(a+h)) ^ (1<<b) ^ (1<<(b+h))
          for h in range(1,n) for a in range(n-h) for b in range(a+1,n-h)}
    unit=[1<<i for i in range(n)]
    rows=unit[:]
    missing=set(goal)
    count=0
    for i,j in circuit(n):
        assert 0<=i<n and 0<=j<n and i!=j
        rows[i]^=rows[j]
        missing.discard(rows[i])
        count+=1
    assert not missing,(n,'missing',sorted(missing)[:10])
    assert rows==unit,(n,rows)
    assert size(n)==len(goal) and excess(n)==count-len(goal)
    return n,len(goal),count,count-len(goal)
if __name__=='__main__':
    for n in range(6,131):
        z=check(n)
        if n<15 or n%10==0:print(*z)
