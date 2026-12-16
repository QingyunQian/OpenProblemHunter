from shoot import Pulse, search, np, json, sys, Path

k=int(sys.argv[1])
duration=float(sys.argv[2])
tag=sys.argv[2]
steps=int(sys.argv[3])
spec=json.loads(Path("task/instances.json").read_text())["tiers"][k-1]
p=Pulse(spec)
n={1:24,2:36,3:48}[k]
s=(np.arange(n)+.5)/n
omega=np.minimum(1.,1.14*np.sin(np.pi*s)**.28)
u=np.column_stack((np.full(n,duration/n),omega,s*0,-1.9+4.6*s))
if len(sys.argv)>4:
    rng=np.random.default_rng(int(sys.argv[4]))
    u[:,2]=rng.normal(0.,.14,n)
    u[:,3]+=rng.normal(0.,.22,n)
    tag+="_"+sys.argv[4]
search(p,u,steps,"run"+tag)
