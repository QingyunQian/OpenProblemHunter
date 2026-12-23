def check(value):
    if not value: raise ArithmeticError("test failed")

from itertools import combinations
count=0
for m in (4,6,8,10):
    K=m//2
    for occ in combinations(range(m),K):
        w=[int(i in occ) for i in range(m)]
        def expand(w):return ''.join('10' if x else '0' for x in w)
        s=expand(w)
        for a in range(1,len(s)-1):
            k=a-s[:a].count('1')
            e=int(s[a-1])
            check(a==k+sum(w[:k])+e)
            for b in range(a+2,len(s)):
                l=b-K+s[b:].count('1')
                f=int(s[b-1])
                check(s[a:b]=='0'*e+expand(w[k+e:l])+'1'*f)
                count+=1
        for j in range(m-1):
            if w[j]!=w[j+1]:
                v=w.copy()
                v[j],v[j+1]=v[j+1],v[j]
                diff=[i for i,(a,b) in enumerate(zip(s,expand(v))) if a!=b]
                check(len(diff)==2 and diff[1]-diff[0]==1)
print("cut reconstructions",count,"and tile exchanges passed")
