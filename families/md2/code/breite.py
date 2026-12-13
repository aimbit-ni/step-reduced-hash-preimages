"""MD2-n (Blockbreite n, Zustand 3n, N = n+2 Durchlaeufe, festes H): Muller-artige Entwurfsfamilie,
Kosten mit direktem Treffen (alt) und mit indirektem Treffen (neu)."""
import json, sys
import gitter as G
from gitter import Gitter, cid, mitm_eval, mitm_eval_sep

def designs(n):
    B=n
    for s in range(1,n):
        for x in range(0,n):
            for y in range(0,n):
                GL=[cid(0,B+i) for i in range(s)]+[cid(1,B+s+j) for j in range(x) if s+j<B]
                GR=[cid(0,B+i) for i in range(s,B)]+[cid(1,2*B+s-1-j) for j in range(y) if s-1-j>=0]
                yield (s,x,y),GL,GR

def best(n, N=None):
    G.set_breite(n)
    N = N or n+2
    out={}
    for O in [(), (cid(1,3*n-1),)]:
        g=Gitter.build(N,(),O); b=g.base()
        cb=b[2]-Gitter.build(N).base()[2]
        for key,GL,GR in designs(n):
            for mode,f in (('alt',mitm_eval),('neu',mitm_eval_sep)):
                r=f(g,b,GL,GR)
                if not r['complete']: continue
                gl,gr=len(r['GL']),len(r['GR'])
                o=len(O)
                if o-cb+r['eEnd']!=0 and N>=n+2: continue
                c=max(o, o-cb+max(gl,gr,r['eMatch']))
                cand=(c,gl+gr,key,o,gl,gr,r['eMatch'],r['eEnd'])
                if mode not in out or cand<out[mode]: out[mode]=cand
    return out

if __name__=='__main__':
    for n in map(int,sys.argv[1:]):
        o=best(n)
        print(json.dumps({'n':n,'N':n+2,'naiv_bytes':n,**{m:dict(zip(['kosten_bytes','summe','entwurf','o','gL','gR','eMatch','eEnd'],v)) for m,v in o.items()}}),flush=True)
