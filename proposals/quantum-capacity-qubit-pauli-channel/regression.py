from verify import check_candidate,H_dist
for p in ([.96,.04/3,.04/3,.04/3],[.79999,.2,.000005,.000005]):
    exact=1-H_dist(p)
    for v in [.72,exact,float("nan")]:
        ok,msg=check_candidate(dict(p=p,rate=v))
        assert ok==(v==exact)
        print(p,v,ok,msg)
