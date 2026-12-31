from html.parser import HTMLParser
import re
class P(HTMLParser):
 def __init__(self):super().__init__();self.s='';self.skip=False
 def handle_starttag(self,t,a):
  if t=='math':self.skip=True;self.s+=' '+dict(a).get('alttext','')+' '
  if t in ['p','h1','h2','h3','h4','tr']:self.s+='\n'
 def handle_endtag(self,t):
  if t=='math':self.skip=False
 def handle_data(self,d):
  if not self.skip:self.s+=d
for i in ('2607.12983','2612.18669'):
 p=P();p.feed(open(i+'.html').read());open(i+'.txt','w').write('\n'.join(' '.join(j.split()) for j in p.s.splitlines() if j.strip()))
