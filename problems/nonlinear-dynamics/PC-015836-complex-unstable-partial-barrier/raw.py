from verify_all import CPP_SOURCE
import tempfile,subprocess
from pathlib import Path
s=CPP_SOURCE.split("// CHECK 1:")[0]+"\n"+CPP_SOURCE[CPP_SOURCE.index('std::printf("\\n--- CHECK 6:'):].split('                    if (s_st <')[0]+r"""
                    std::printf("%.5f %d %d %.10g %lld %lld %lld %.12g\n",K1,Ks[ki],j,c_grid[j],(long long)s_st,(long long)s_out,(long long)s_in,double(s_out)/s_st);
                    if (s_st<=0 || s_out-s_in!=s_st) return 1;
                }
            }
        }
    }
}
"""
with tempfile.TemporaryDirectory() as d:
    f=str(Path(d)/'raw')
    subprocess.run(['g++','-std=c++17','-O3','-x','c++','-','-o',f],input=s,text=True,check=True)
    rows={}
    for l in subprocess.check_output([f],text=True).splitlines():
        if len(l.split())!=8 or not l.startswith('0.'):continue
        print(l)
        k,h,j,c,a,b,d,r=l.split()
        rows.setdefault((k,h),[]).append((float(r),j,c))
    assert len(rows)==8
    for k,v in rows.items():
        assert len(v)==29
        print("minimum",k,min(v))
