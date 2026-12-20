from verify import check_candidate
for v in (.060,.1887,float('nan'),.1):
    ok,msg=check_candidate(dict(p=[.75,1/12,1/12,1/12],rate=v))
    assert ok==(v==.1)
    print(v,ok,msg)
