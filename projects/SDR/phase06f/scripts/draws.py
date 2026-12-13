from common import *
import numpy as np
data=np.load(D/'data/main_draws.npz',allow_pickle=False)
out=[];holm=0
for r in sorted(rows(P/'F2B.tsv'),key=lambda v:float(v['p'])):
 key=r['family']+r['mode']+r['stat']
 v=data[key];n=int(r['n']);hit=int((v>=int(r['num'])).sum())
 assert len(v)==99999 and int(r['exceed'])==hit and abs(v.mean()/n-float(r['mean']))<1e-12
 p=(hit+1)/100000
 holm=max(holm,min(1,(32-len(out))*p))
 assert abs(holm-float(r['holm']))<1e-10
 out.append([key,n,hit,p,holm])
assert len(out)==32
tab(L/'draws.tsv',out,'array n exceed p holm')
