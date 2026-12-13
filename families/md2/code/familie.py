"""Systematische Entwurfsfamilie: Teilung der Nachrichtenbytes (L: a_0..a_{s-1}, R: a_s..a_15),
Zusatzratezellen in Zeile 1 (L: Spalten 16+s.., R: Spalten 32+s-1 abwaerts), festgelegte Bytes F
(freie Wahl, hoechstens 17-N) an den Raendern beider Seiten. Kosten wie entwurf.py."""
import itertools, json, sys
import os
from gitter import Gitter, cid, mitm_eval, mitm_eval_sep
EV = mitm_eval_sep if os.environ.get('MD2_SEP') == '1' else mitm_eval
def top(i): return cid(0,16+i)
EXTRA={18:(cid(1,47),)}
def run(N, maxextra=8):
    out=None
    fmax=max(0,17-N)
    for s in range(1,16):
      for fl in range(0,min(fmax,s)+1):
        for fr in range(0,min(fmax-fl,16-s)+1):
          F=tuple(range(fl))+tuple(range(16-fr,16))
          g=Gitter.build(N,F,EXTRA.get(N,())); b=g.base()
          for x in range(0,maxextra):
            for y in range(0,maxextra):
              GL=[top(i) for i in range(s) if i not in F]+[cid(1,16+s+j) for j in range(x) if s+j<16]
              GR=[top(i) for i in range(s,16) if i not in F]+[cid(1,32+s-1-j) for j in range(y) if s-1-j>=0]
              r=EV(g,b,GL,GR); r.pop('trennbar_abgeleitet',None)
              if not r['complete']: continue
              gL,gR=len(r.pop('GL')),len(r.pop('GR'))
              cost=max(gL,gR,r['eMatch'])+max(0,-r['eEnd'])
              key=(cost,gL+gR)
              if out is None or key<out[0]:
                  out=(key,dict(s=s,F=F,x=x,y=y,**r))
    return out
for N in map(int,sys.argv[1:]):
    o=run(N)
    print(json.dumps({'N':N,'kosten_bytes':o[0][0],'einfach':N-1,**o[1]}),flush=True)
