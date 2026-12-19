exec(open('gpu.py').read())
patch('if(k&&m&&b.c)cblas_dgemm(CblasRowMajor,transpose?CblasTrans:CblasNoTrans,CblasNoTrans,m,b.c,k,1.,a.a.data(),a.c,b.a.data(),b.c,0.,d.a.data(),d.c);', '''if(k&&m&&b.c)for(int i=0;i<k;i+=224)cblas_dgemm(CblasRowMajor,transpose?CblasTrans:CblasNoTrans,CblasNoTrans,m,b.c,min(224,k-i),1.,a.a.data()+(transpose?i*a.c:i),a.c,b.a.data()+i*b.c,b.c,i?1.:0.,d.a.data(),d.c);''')
patch('vector<array<double,20*16>> weights(h);\n   for(int col=0;col<k;col++){','''#pragma omp parallel for schedule(dynamic,32)
   for(int col=0;col<k;col++){
     vector<array<double,20*16>> weights(h);''')
patch('for(int i=0;i<q[a].size();i++){','#pragma omp parallel for schedule(static)\n     for(int i=0;i<q[a].size();i++){')
patch('int main(int argc,char**argv){',Path('cache.inc').read_text()+'''
int main(int argc,char**argv){
 if(argc>=4&&string(argv[1])=="prep"){
  init(20);initcg();for(int i=2;i<argc;i++)assemble(atoi(argv[i]));return 0;
 }
 if(argc>=6&&string(argv[1])=="scan"){
  init(20);initcg();V js;for(int i=5;i<argc;i++)js.push_back(atof(argv[i]));
  evalcache(atoi(argv[2]),js,atoi(argv[3]),atoi(argv[4]));return 0;
 }''')
Path('cache.cpp').write_text(src)

