rows=[]
for line in open("bipbins.txt"):
    x=line.split()
    p,q,r,s,h,y,d=map(int,x[:7])
    rows.append((p,q,r,s,h,y/d))
for c in [.0019,.002,.0021,.003,.004,.005]:
    lower,upper=0,1
    flat=[]
    for p,q,r,s,h,v in rows:
        u=v+.002*(s-r)+c*(h-2*p)
        if p<q:lower=max(lower,u/(p-q))
        elif p>q:upper=min(upper,u/(p-q))
        elif u<0:flat.append((u,(p,q,r,s,h)))
    print(c,lower,upper,len(flat),sorted(flat)[:2])
print(sorted([(v-.002*(r-s)-.03*(p-q)-.002*(2*p-h),(p,q,r,s,h))for p,q,r,s,h,v in rows])[:5])
