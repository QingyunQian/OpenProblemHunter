exec(open('parent.py').read())
patch('auto vals=hermitian(H,n,true);','''auto vals=hermitian(H,n,true);
     printf("SPEC %d %d %d %d %d",f,k.x,k.y,k.mult,n);
     for(double v:vals)printf(" %.17g",v);
     printf("\\n");''')
Path('spectrum.cpp').write_text(src)

