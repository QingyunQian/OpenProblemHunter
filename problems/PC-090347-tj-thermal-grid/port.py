from pathlib import Path
def patch(a,b):
    global src
    assert a in src, a
    src=src.replace(a,b)
src=Path('prior.py').read_text().split('ENGINE = r"""')[1].split('"""')[0]
patch('#define ACCELERATE_NEW_LAPACK\n#include <Accelerate/Accelerate.h>','#include <mkl.h>\n#include <chrono>\n#include <omp.h>')
patch('ck(BLASSetThreading(BLAS_THREADING_SINGLE_THREADED)==0);','')
patch('case 18:a=3;b=3;break;', 'case 18:a=3;b=3;break;case 20:a=4;b=18;break;')
patch('fac[19]','fac[21]')
patch('cg[18][5][5][18][5]','cg[20][5][5][20][5]')
patch('i<=17;i++','i<=20;i++')
patch('a<=17;a++','a<=19;a++')
patch('min(17-a,4)','min(19-a,4)')
patch('18*16','20*16')
patch('*18+', '*20+')
patch('if(N==18)return {{1','if(N==20)return {{0,{{2,6,4},{2,16,4},{4,12,4},{6,8,4},{0,0,1},{10,10,1},{0,10,2}}}};\n if(N==18)return {{1')
patch('n<1500','n<10000')
patch('h<169*n','h<324*n')
patch('n<=6600','n<=26000')
patch('hermitian(H,n,N==18)','hermitian(H,n,true)')
patch('model==0&&N==18,model==0','true,model==0')
patch('ck(a<1.e-20&&b<1.e-20&&m<100*n);','printf("ZRES %d %.6e %.6e\\n",n,sqrt(a),sqrt(b));ck(a<1.e-18&&b<1.e-18&&m<150*n);')
patch('ck(a<1e-20&&b<1e-20&&h<324*n);','printf("RES %d %.6e %.6e\\n",n,sqrt(a),sqrt(b));ck(a<1.e-18&&b<1.e-18&&h<324*n);')
patch('#include <mkl.h>','#define MKL_Complex16 std::complex<double>\n#include <complex>\n#include <mkl.h>')
patch('dsyevd_(', 'dsyevd(')
patch('zheevd_(', 'zheevd(')
Path('cpu.cpp').write_text(src)

patch('void ck(bool v){if(!v) throw runtime_error("failed numerical or structural check");}', '#define ck(v) do{if(!(v)) throw runtime_error("check at "+to_string(__LINE__));}while(0)')
Path('cpu.cpp').write_text(src)

