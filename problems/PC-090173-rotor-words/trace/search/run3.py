from choices import *
# evaluate run length 3 with adjacent run lengths 1,2,3, also test run 4
if __name__=='__main__':
 from trycycles import *
 for w in ['111010','1110110','11101110','1110100','11101100','1111010','11110110','111101110']:
  cycles(w)
