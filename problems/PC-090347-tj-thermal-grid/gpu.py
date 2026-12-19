exec(open('port.py').read())
patch('V diag(Mat& H,bool test){',Path('cuda.inc').read_text()+'\nV diag(Mat& H,bool test){\n if(H.r>=1300)return gdiag(H);')
patch('ck(argc>=6);','if(argc==2){bench(atoi(argv[1]));return 0;}ck(argc>=6);')
Path('gpu.cpp').write_text(src)

