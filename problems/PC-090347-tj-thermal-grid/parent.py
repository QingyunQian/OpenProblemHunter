exec(open('port.py').read())
patch('cblas_zgemm(CblasRowMajor,CblasNoTrans,CblasNoTrans,n,n,n,&one,u.data(),n,h.data(),n,&zero,R.data(),n);','for(int i=0;i<n;i+=96)cblas_zgemm(CblasRowMajor,CblasNoTrans,CblasNoTrans,n,n,min(96,n-i),&one,u.data()+i,n,h.data()+i*n,n,i?&one:&zero,R.data(),n);')
patch('cblas_zgemm(CblasRowMajor,CblasConjTrans,CblasNoTrans,n,n,n,&one,u.data(),n,u.data(),n,&zero,R.data(),n);','for(int i=0;i<n;i+=96)cblas_zgemm(CblasRowMajor,CblasConjTrans,CblasNoTrans,n,n,min(96,n-i),&one,u.data()+i*n,n,u.data()+i*n,n,i?&one:&zero,R.data(),n);')
Path('parent.cpp').write_text(src)

