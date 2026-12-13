// d1n33.cu — N33 variant of d1gpu4.cu (2026-09-24): target registers Q29..Q32 fixed, Q28 variable,
// determined per outcome by round-3 step 32 (W5 = t20 side): Q28 = c32 - W5. Everything else as design D1.
// d1gpu4.cu — uniform GPU pipeline (stage 1 | reachability kernel | BFS over all 32 bits | 4-block | triple) of of design D1 (code/d1search.c) for the N32 preimage search (2026-09-23).
// Task: MD5 compression, first 32 steps, standard IV, raw 64-byte block, state before feed-forward,
// target E138 n28-t00 = 569fae40d764447e70ada721c2af1a70. Any block M with C_32(M)=T counts.
// Kernel 1: stage-1 outcomes (Q15,Q18 = ~0 minus a few zeros; Q17's non-neutral bits) -> reachable ones queued.
// Kernel 2: per queued outcome: steering DFS over Q6 (condition A + fixed Q17 bits), 4-block by
//           linearization mod 2^32-1 + mask consistency, triple by linearization, check C18.
// Compile: nvcc -O3 -arch=native -o d1gpu d1gpu.cu      Local logic test: g++ -O2 -x c++ -DEMU d1gpu.cu -o d1emu
// Usage: d1n33 seed batch_start batches iters_per_thread grid block [z15=3 z18=4 K=48 maxseconds mgmax=12]
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#ifdef EMU
#define __global__
#define __device__
#define __host__
#define __constant__ static
struct dim3_ { unsigned x; }; static dim3_ blockIdx, threadIdx, blockDim, gridDim;
static unsigned atomicAdd(unsigned *p, unsigned v){ unsigned o=*p; *p+=v; return o; }
static unsigned long long atomicAdd(unsigned long long *p, unsigned long long v){ unsigned long long o=*p; *p+=v; return o; }
struct uint2 { unsigned x,y; }; static inline uint2 make_uint2(unsigned a,unsigned b){ uint2 r; r.x=a; r.y=b; return r; }
struct uint4 { unsigned x,y,z,w; }; static inline uint4 make_uint4(unsigned a,unsigned b,unsigned c,unsigned d){ uint4 r; r.x=a; r.y=b; r.z=c; r.w=d; return r; }
#define HD
#define DV
#define POPC(x) __builtin_popcount(x)
#else
#define HD __host__ __device__
#define DV __device__
#define POPC(x) __popc(x)
#endif
static const uint64_t N=0xFFFFFFFFull;
#define ONES 0xFFFFFFFFu
#define A0 0x67452301u
#define B0 0xEFCDAB89u
#define C0 0x98BADCFEu
#define D0 0x10325476u
// N33 target = E138 n28-t00 read as 33-step state: A=Q29, D=Q30, C=Q31, B=Q32
#define T29 0x40ae9f56u
#define T30 0x701aafc2u
#define T31 0x21a7ad70u
#define T32 0x7e4464d7u
#define K32 0xFFFA3942u
struct Cst { uint32_t K[32]; uint32_t c30,c32; int mgmax; uint64_t W4[64]; uint32_t W32[64]; int NW; uint64_t lam3,lam3g,lam3r,lam4i; uint64_t B1,B2; int z15,z18; };
__constant__ Cst cc;
static Cst hc;
#ifdef EMU
static unsigned long long g_nodes=0;
#endif
HD static inline int ctz64(uint64_t x){
#ifdef __CUDA_ARCH__
  return __ffsll((long long)x)-1;
#else
  return __builtin_ctzll(x);
#endif
}
#define CTZ64(x) ctz64(x)
HD static inline uint32_t rotl(uint32_t x,int s){ return (x<<s)|(x>>(32-s)); }
HD static inline uint32_t rotr(uint32_t x,int s){ return (x>>s)|(x<<(32-s)); }
#define F(x,y,z) (((x)&(y))|(~(x)&(z)))
#define G(x,y,z) (((z)&(x))|(~(z)&(y)))
HD static inline uint64_t fold(uint64_t x){ x=(x&0xFFFFFFFFull)+(x>>32); x=(x&0xFFFFFFFFull)+(x>>32); return x==N?0:x; }
HD static inline uint64_t md(int64_t x){ if(x>=0) return fold((uint64_t)x); uint64_t y=fold((uint64_t)(-x)); return y?N-y:0; }
HD static inline uint64_t mulN(uint64_t a,uint64_t b){ return fold(a*b); }
HD static inline uint64_t pw(int e){ return (1ull<<(((e%32)+32)%32)); }
HD static inline uint64_t sm(uint64_t *s){ uint64_t z=(*s+=0x9E3779B97F4A7C15ull); z=(z^(z>>30))*0xBF58476D1CE4E5B9ull; z=(z^(z>>27))*0x94D049BB133111EBull; return z^(z>>31); }
// ---- shared model functions (take constants by reference so host and device agree) ----
HD static inline void seq6(const Cst&c,uint32_t L29c,uint32_t Q15,uint32_t Q17,uint32_t Q18,uint32_t*Q){
  const uint32_t*K=c.K;
  uint32_t L19=rotr(ONES-Q18,20)-Q15-((Q18&Q15)|(Q17&~Q15))-K[19]; Q[0]=B0+rotl(L19+A0+F(B0,C0,D0)+K[0],7);
  Q[1]=Q[0]+rotl(1u-Q15-K[16]+D0+F(Q[0],B0,C0)+K[1],12);
  Q[2]=Q[1]+rotl(L29c+C0+F(Q[1],Q[0],B0)+K[2],17);
  Q[3]=Q[2]+rotl(2u-K[26]+B0+F(Q[2],Q[1],Q[0])+K[3],22);
  Q[4]=Q[3]+rotl(2u-K[23]+Q[0]+F(Q[3],Q[2],Q[1])+K[4],7);
  Q[5]=Q[4]+rotl(0u-Q15-(Q17|Q18)-K[20]+Q[1]+F(Q[4],Q[3],Q[2])+K[5],12); }
HD static inline int a_reach(uint32_t Mg,uint32_t T28,uint32_t a,uint32_t Q4,uint32_t D){
  int R=1;
  for(int j=0;j<32;j++){ int aj=(a>>j)&1,q4j=(Q4>>j)&1,dj=(D>>j)&1,need=!((Mg>>j)&1),tj=(T28>>j)&1; int NR=0;
    for(int d=0;d<2;d++) if(R>>d&1) for(int v=0;v<=dj;v++){ int Fj=q4j^v; int kj=aj^Fj^d; if(need && kj!=tj) continue; int nd=(aj&Fj)|(aj&d)|(Fj&d); NR|=1<<nd; }
    R=NR; if(!R) return 0; }
  return 1; }
HD static inline uint32_t phi4(const Cst&c,uint32_t T28,uint32_t c31p,uint32_t Q4,uint32_t Q5,uint32_t Q6,uint32_t u,uint32_t*q8,uint32_t*q9,uint32_t*q24){
  const uint32_t*K=c.K;
  uint32_t Q8=Q6+rotl(rotr(u+1u,20)+2u-K[27]+Q4+(Q6|Q5)+K[8],7);
  uint32_t Q9=u-c31p-1u-Q8-K[12];
  uint32_t Q24=rotr(T28-u,5)-u-K[28]+Q9+K[13];
  *q8=Q8;*q9=Q9;*q24=Q24;
  return rotr(Q24+1u,5)+2u-K[24]-(rotr(Q9-Q8,12)-Q5-Q6-K[9]); }
HD static inline uint64_t beta4(const Cst&c,uint32_t T28,uint32_t c31p,uint32_t Q4,uint32_t Q5,uint32_t Q6){
  const uint32_t*K=c.K;
  uint64_t k27=md((int64_t)2-K[27]+Q4+(uint64_t)(Q6|Q5)+K[8]);
  uint64_t c8=md((int64_t)Q6+(int64_t)pw(19)+(int64_t)mulN(pw(7),k27));
  uint64_t c9=md(-(int64_t)c31p-1-(int64_t)K[12]-(int64_t)c8);
  uint64_t c24=md((int64_t)mulN(pw(27),T28)-K[28]+(int64_t)c9+K[13]);
  return md((int64_t)mulN(pw(27),md((int64_t)c24+1))+2-(int64_t)K[24]-(int64_t)mulN(pw(20),md((int64_t)c9-(int64_t)c8))+Q5+Q6+K[9]); }
struct Tri { uint32_t Q6,Q9,Q8,Q15,Q17,Q18,Q24; };
HD static inline uint32_t phi3(const Cst&c,const Tri&t,uint32_t Q10,uint32_t*q14,uint32_t*q21){
  const uint32_t*K=c.K;
  uint32_t R21=rotr(Q10-t.Q9,17)-t.Q6-F(t.Q9,t.Q8,t.Q6)-K[10]+t.Q17-1u+K[21];
  uint32_t Q21=rotl(R21,9)-1u;
  uint32_t L25=rotr(~t.Q24,9)-Q21-t.Q24-K[25];
  uint32_t Q14=rotl(L25+Q10-1u+K[14],17)-1u;
  *q14=Q14;*q21=Q21;
  return (rotr(~Q21,14)-t.Q18-Q21-K[22])-(rotr(t.Q15-Q14,22)+1u-K[15]); }
HD static inline int solve3(const Cst&c,uint64_t v,uint32_t*xs){
  if(v%c.lam3g) return 0; uint64_t Ng=N/c.lam3g; uint64_t x0=((v/c.lam3g)%Ng)*c.lam3r%Ng; int n=0;
  for(uint64_t k=0;k<c.lam3g;k++){ uint64_t x=x0+k*Ng; xs[n++]=(uint32_t)x; if(x==0) xs[n++]=ONES; } return n; }

// ======== d1gpu2: level-synchronous BFS (bits 0..15) + per-subtask DFS (bits 16..31) ========
struct Hit { uint32_t Q15,Q18,Q17b,Q6,u,Q10; };
enum { S_OUT=0, S_REACH, S_PART, S_Q6, S_CONS, S_TRI, S_BAD, S_OVF, S_GEN, S_N };
struct OC { uint32_t Q15,Q18,Q17b,Zm,Q2,Q3,Q4,Q5,a,D,kap,uB0,T28,Mg,c31p,L29c; uint64_t can[33]; };
// per-outcome constants from Q28 = T28 = c32 - W5, W5 = -Q15 - (Q17|Q18) - K20
struct TT { uint32_t T28,Mg,c31p,L29c; };
HD static inline TT tconst(const Cst&c,uint32_t Q15,uint32_t Q17b,uint32_t Q18){ TT t; const uint32_t*K=c.K;
  uint32_t W5=0u-Q15-(Q17b|Q18)-K[20]; t.T28=c.c32-W5; t.Mg=T29^t.T28;
  t.c31p=rotr(T31-T30,20)-G(T30,T29,t.T28)-K[31]; t.L29c=rotr(T29-t.T28,9)+1u-t.T28-K[29]; return t; }
#define SPLIT 32
// one bit step of the Q6-domain steering (chains alpha,delta natural; beta wraps at m=15/j=0, resets j=17; gamma resets j=8)
HD static inline int step6(const Cst&c,const OC&o,int j,int s,int v,int*ns){
  int b=s&1, d=(s>>1)&1, bb=(s>>2)&1, cq=(s>>3)&1; if(j==17) bb=0; if(j==8) cq=0;
  int m=(j-17)&31, i=(j-8)&31;
  int q5=(o.Q5>>j)&1; int x1=v^q5^b; int nb=((!v)&q5)|((!(v^q5))&b);
  int Fj=((o.Q4>>j)&1)^(v&((o.D>>j)&1)); int aj=(o.a>>j)&1; int kj=aj^Fj^d; int nd=(aj&Fj)|(aj&d)|(Fj&d);
  if(!((o.Mg>>j)&1) && kj!=(int)((o.T28>>j)&1)) return 0;
  int km=(o.kap>>m)&1; int x3=x1^km^bb; int nbb=((!x1)&km)|((!(x1^km))&bb);
  int q15i=(o.Q15>>i)&1; int q17=x3^q15i^cq; int ncc=(x3&q15i)|(x3&cq)|(q15i&cq);
  if(((o.Zm>>i)&1) && q17!=(int)((o.Q17b>>i)&1)) return 0;
  *ns=nb|(nd<<1)|(nbb<<2)|(ncc<<3)|(s&0x30); return 1; }   // bits 4,5 carry the guess (gb,gc)
// backward reachability: can[j] bit s set iff from depth j with state s a valid full assignment exists
HD static inline int build_can(const Cst&c,OC&o){
  uint64_t fin=0; for(int st=0;st<64;st++){ int bb=(st>>2)&1, cq=(st>>3)&1, gb=(st>>4)&1, gc=(st>>5)&1; if(bb==gb && cq==gc) fin|=1ull<<st; }
  // forward reachable sets fw[j]
  uint64_t fw[33]; fw[0]=0; for(int g=0;g<4;g++){ int st0=((g&1)<<2)|(((g>>1)&1)<<3)|((g&1)<<4)|(((g>>1)&1)<<5); fw[0]|=1ull<<st0; }
  for(int j=0;j<32;j++){ uint64_t cur=fw[j], nx=0; while(cur){ int st=CTZ64(cur); cur&=cur-1; for(int v=0;v<2;v++){ int ns; if(step6(c,o,j,st,v,&ns)) nx|=1ull<<ns; } } fw[j+1]=nx; if(!nx){ return 0; } }
  if(!(fw[32]&fin)) return 0;
  o.can[32]=fin&fw[32];
  for(int j=31;j>=0;j--){ uint64_t m=0; uint64_t nxt=o.can[j+1]; uint64_t cur=fw[j];
    while(cur){ int st=CTZ64(cur); cur&=cur-1; for(int v=0;v<2;v++){ int ns; if(step6(c,o,j,st,v,&ns) && ((nxt>>ns)&1)){ m|=1ull<<st; break; } } }
    o.can[j]=m; }
  uint64_t init=0; for(int g=0;g<4;g++){ int st0=((g&1)<<2)|(((g>>1)&1)<<3)|((g&1)<<4)|(((g>>1)&1)<<5); init|=1ull<<st0; }
  return (o.can[0]&init)!=0; }
// handle one valid Q6 of outcome o: 4-block + consistency + triple + C18
DV static inline void handle_q6(const Cst&c,const OC&o,uint32_t Q6,uint64_t*rng,unsigned long long*st,Hit*hits,unsigned*nhit,unsigned hitcap){
  const uint32_t*K=c.K;
  uint32_t Q17=o.Q15+rotl(rotr(Q6-o.Q5,17)-o.kap,9);
  uint32_t k30=c.c30+o.Q3+F(Q6,o.Q5,o.Q4);
  if((Q17&o.Zm)!=o.Q17b || ((k30^o.T28)&~o.Mg)!=0){ st[S_BAD]++; return; }
  st[S_Q6]++;
  uint32_t gs=(k30^o.T28)&o.Mg;
  uint32_t u0=(uint32_t)fold((uint64_t)o.uB0 + mulN(c.B1,Q6) + mulN(c.B2,(uint64_t)(Q6|o.Q5)));
  for(int w=0;w<c.NW;w++){ uint32_t ww=c.W32[w]; uint32_t uu=u0-ww; if(u0<ww) uu-=1u;
    if(((uu&o.Mg)!=gs) && !(uu==0 && ((ONES&o.Mg)==gs))) continue;
    for(int alt=0;alt<(uu==0?2:1);alt++){ uint32_t u=alt?ONES:uu; if((u&o.Mg)!=gs) continue;
      uint32_t q8,q9,q24; if(phi4(c,o.T28,o.c31p,o.Q4,o.Q5,Q6,u,&q8,&q9,&q24)!=0) continue;
      st[S_CONS]++;
      Tri tr={Q6,q9,q8,o.Q15,Q17,o.Q18,q24};
      uint32_t seen[48]; int ns=0;
      for(int smp=0;smp<96 && ns<48;smp++){ uint32_t x=(uint32_t)sm(rng),a1,b1; uint64_t v=md((int64_t)fold(phi3(c,tr,x,&a1,&b1))-(int64_t)mulN(c.lam3,x));
        int dup=0; for(int k=0;k<ns;k++) if(seen[k]==(uint32_t)v){dup=1;break;} if(dup) continue; seen[ns++]=(uint32_t)v;
        uint32_t xs[16]; int nxs=solve3(c,md(-(int64_t)v),xs);
        for(int t=0;t<nxs;t++){ uint32_t Q10=xs[t],Q14,Q21; if(phi3(c,tr,Q10,&Q14,&Q21)!=0) continue;
          st[S_TRI]++;
          uint32_t L18=rotr(o.Q18-Q17,14)-Q14-(Q17&o.Q15)-K[18]; uint32_t R18=rotr(0u-Q10,22)-Q6-F(Q10,q9,q8)-K[11];
          if(L18==R18){ unsigned h=atomicAdd(nhit,1u); if(h<hitcap){ hits[h].Q15=o.Q15; hits[h].Q18=o.Q18; hits[h].Q17b=o.Q17b; hits[h].Q6=Q6; hits[h].u=u; hits[h].Q10=Q10; } } } } } } }
#ifdef EMU
static unsigned walloc(unsigned*ctr,unsigned n){ unsigned o=*ctr; *ctr+=n; return o; }
#else
__device__ static inline unsigned walloc(unsigned*ctr,unsigned n){
  unsigned lane=threadIdx.x&31; unsigned x=n;
  for(int off=1;off<32;off<<=1){ unsigned y=__shfl_up_sync(0xffffffffu,x,off); if(lane>=off) x+=y; }
  unsigned total=__shfl_sync(0xffffffffu,x,31); unsigned base=0;
  if(lane==31 && total) base=atomicAdd(ctr,total);
  base=__shfl_sync(0xffffffffu,base,31); return base+x-n; }
#endif
#ifdef EMU
#define CST hc
#else
#define CST cc
#endif
__global__ void k_gen(uint64_t seed,unsigned long long batch,int iters,OC*ocs,unsigned*on,unsigned ocap,unsigned long long*stats){
  const Cst&c=CST; unsigned tid=blockIdx.x*blockDim.x+threadIdx.x;
  uint64_t s=seed*0x100000001B3ull ^ (batch*0x9E3779B97F4A7C15ull) ^ ((uint64_t)tid*0xD1B54A32D192ED03ull);
  unsigned long long nout=0,nre=0,ngen=0;
  for(int it=0;it<iters;it++){
    uint32_t Z15=0,Z18=0; while(POPC(Z15)<c.z15) Z15|=1u<<(sm(&s)&31); while(POPC(Z18)<c.z18) Z18|=1u<<(sm(&s)&31);
    uint32_t Q15=~Z15,Q18=~Z18,Zm=Z15|Z18; uint32_t Q17b=(uint32_t)sm(&s)&Zm; uint32_t Q[6]; TT tt=tconst(c,Q15,Q17b,Q18);
    if(POPC(tt.Mg)>c.mgmax){ ngen++; it--; continue; }
    seq6(c,tt.L29c,Q15,Q17b,Q18,Q); nout++;
    uint32_t a=c.c30+Q[3], D=Q[5]^Q[4];
    if(!a_reach(tt.Mg,tt.T28,a,Q[4],D)) continue;
    nre++;
    { OC o; o.Q15=Q15;o.Q18=Q18;o.Q17b=Q17b;o.Zm=Zm;o.Q2=Q[2];o.Q3=Q[3];o.Q4=Q[4];o.Q5=Q[5];o.a=a;o.D=D;
      o.kap=1u-Q15-c.K[17]+Q[2]+F(Q[5],Q[4],Q[3])+c.K[6]; o.T28=tt.T28; o.Mg=tt.Mg; o.c31p=tt.c31p; o.L29c=tt.L29c;
      o.uB0=(uint32_t)fold( mulN(md(-(int64_t)beta4(c,tt.T28,tt.c31p,Q[4],Q[5],0u)),c.lam4i) + N - mulN(c.B2,(uint64_t)Q[5]) );
      unsigned k=atomicAdd(on,1u); if(k<ocap) ocs[k]=o; } }
  atomicAdd(&stats[S_OUT],nout); atomicAdd(&stats[S_REACH],nre); atomicAdd(&stats[S_GEN],ngen+nout); }
__global__ void k_can(OC*ocs,unsigned n,unsigned long long*stats){
  const Cst&c=CST; unsigned tid=blockIdx.x*blockDim.x+threadIdx.x; unsigned nth=gridDim.x*blockDim.x; unsigned long long live=0;
  for(unsigned e=tid;e<n;e+=nth){ if(build_can(c,ocs[e])) live++; else ocs[e].can[0]=0; }
  if(live) atomicAdd(&stats[S_PART],live); }
// partial: w0 = outcome index (24 bits) | state (6 bits) << 24 ; w1 = prefix bits
__global__ void k_init(unsigned n,const OC*ocs,uint2*P,unsigned*pn){
  unsigned tid=blockIdx.x*blockDim.x+threadIdx.x; unsigned nth=gridDim.x*blockDim.x;
  for(unsigned e=tid;e<4*n;e+=nth){ unsigned r=e>>2, g=e&3; int st0=((g&1)<<2)|(((g>>1)&1)<<3)|((g&1)<<4)|(((g>>1)&1)<<5);
    P[e]=make_uint2(r|((unsigned)st0<<24)|(((ocs[r].can[0]>>st0)&1)?0u:0x40000000u),0u); }   // bit30 marks dead start
  if(tid==0) *pn=4*n; }
__global__ void k_level(int j,const OC*ocs,const uint2*P,unsigned np,uint2*Pn,unsigned*pnn,unsigned cap,unsigned long long*stats){
  const Cst&c=CST; unsigned tid=blockIdx.x*blockDim.x+threadIdx.x; unsigned nth=gridDim.x*blockDim.x;
  unsigned rounds=(np+nth-1)/nth; unsigned long long ovf=0;
  for(unsigned rd=0;rd<rounds;rd++){ unsigned e=rd*nth+tid; uint2 ch[2]; unsigned nc=0;
    if(e<np && !(P[e].x&0x40000000u)){ uint2 p=P[e]; unsigned r=p.x&0xFFFFFFu; int s=(p.x>>24)&0x3F; const OC&o=ocs[r]; uint64_t cn1=o.can[j+1];
      for(int v=0;v<2;v++){ int ns; if(step6(c,o,j,s,v,&ns) && ((cn1>>ns)&1)){ ch[nc++]=make_uint2(r|((unsigned)ns<<24),p.y|((uint32_t)v<<j)); } } }
    unsigned base=walloc(pnn,nc);
    for(unsigned k=0;k<nc;k++){ if(base+k<cap) Pn[base+k]=ch[k]; else ovf++; } }
  if(ovf) atomicAdd(&stats[S_OVF],ovf); }
__global__ void k_sub(const OC*ocs,const uint2*P,unsigned np,uint2*Q,unsigned*qn,unsigned qcap,unsigned long long*stats){
  const Cst&c=CST; unsigned tid=blockIdx.x*blockDim.x+threadIdx.x; unsigned nth=gridDim.x*blockDim.x;
  unsigned long long ovf=0; unsigned rounds=(np+nth-1)/nth;
  for(unsigned rd=0;rd<rounds;rd++){ unsigned e=rd*nth+tid; uint32_t outq[8]; unsigned no=0; int more=1;
    uint2 p; unsigned r=0; int s0=0; if(e<np){ p=P[e]; r=p.x&0xFFFFFFu; s0=(p.x>>24)&0x3F; } else more=0;
    int gb=(s0>>4)&1, gcg=(s0>>5)&1;
    uint32_t pre[33]; uint8_t sts[33],vn[33]; int dep=SPLIT; if(more){ pre[SPLIT]=p.y; sts[SPLIT]=(uint8_t)s0; vn[SPLIT]=0; } else dep=SPLIT-1;
    const OC&o=ocs[r];
    while(1){
      // flush buffered outputs when full or when this lane is done; all lanes of the warp take part in walloc
      int done=(dep<SPLIT);
      int need = (no==8) || (done && no>0);
#ifndef EMU
      unsigned anyneed=__ballot_sync(0xffffffffu, need); unsigned alldone=__ballot_sync(0xffffffffu, done && !need);
      if(anyneed){ unsigned cnt= need? no:0; unsigned base=walloc(qn,cnt); for(unsigned k=0;k<cnt;k++){ if(base+k<qcap) Q[base+k]=make_uint2(r,outq[k]); else ovf++; } if(need) no=0; }
      if(alldone==0xffffffffu) break;
#else
      if(need){ unsigned base=walloc(qn,no); for(unsigned k=0;k<no;k++){ if(base+k<qcap) Q[base+k]=make_uint2(r,outq[k]); else ovf++; } no=0; }
      if(done) break;
#endif
      if(done) continue;
      if(dep==32){ int s=sts[32]; dep--; if(((s>>2)&1)!=gb || ((s>>3)&1)!=gcg) continue; outq[no++]=pre[32]; continue; }
      if(vn[dep]>1){ dep--; continue; }
      int v=vn[dep]++; int ns; if(!step6(c,o,dep,sts[dep],v,&ns) || !((o.can[dep+1]>>ns)&1)) continue;
      pre[dep+1]=pre[dep]|((uint32_t)v<<dep); sts[dep+1]=(uint8_t)ns; vn[dep+1]=0; dep++; } }
  if(ovf) atomicAdd(&stats[S_OVF],ovf); }
// uniform 4-block check over (r,Q6) pairs; consistent instances go to C (r,Q6,u)
__global__ void k_check(const OC*ocs,const uint2*Q,unsigned nq,uint4*C,unsigned*cn,unsigned ccap,unsigned long long*stats){
  const Cst&c=CST; unsigned tid=blockIdx.x*blockDim.x+threadIdx.x; unsigned nth=gridDim.x*blockDim.x;
  unsigned long long nbad=0,ncons=0;
  for(unsigned e=tid;e<nq;e+=nth){ uint2 q=Q[e]; q.x&=0xFFFFFFu; const OC&o=ocs[q.x]; uint32_t Q6=q.y;
    uint32_t k30=c.c30+o.Q3+F(Q6,o.Q5,o.Q4);
    uint32_t gs=(k30^o.T28)&o.Mg;
    uint32_t u0=(uint32_t)fold((uint64_t)o.uB0 + mulN(c.B1,Q6) + mulN(c.B2,(uint64_t)(Q6|o.Q5)));
    for(int w=0;w<c.NW;w++){ uint32_t ww=c.W32[w]; uint32_t uu=u0-ww; if(u0<ww) uu-=1u;
      if(((uu&o.Mg)!=gs) && !(uu==0 && ((ONES&o.Mg)==gs))) continue;
      for(int alt=0;alt<(uu==0?2:1);alt++){ uint32_t u=alt?ONES:uu; if((u&o.Mg)!=gs) continue;
        uint32_t q8,q9,q24; if(phi4(c,o.T28,o.c31p,o.Q4,o.Q5,Q6,u,&q8,&q9,&q24)!=0) continue;
        ncons++; unsigned k=atomicAdd(cn,1u); if(k<ccap) C[k]=make_uint4(q.x,Q6,u,0); } } }
  if(ncons) atomicAdd(&stats[S_CONS],ncons); if(nbad) atomicAdd(&stats[S_BAD],nbad); }
// triple + C18 for consistent instances
__global__ void k_tri(uint64_t seed,unsigned long long batch,const OC*ocs,const uint4*C,unsigned nc,unsigned long long*stats,Hit*hits,unsigned*nhit,unsigned hitcap){
  const Cst&c=CST; const uint32_t*K=c.K; unsigned tid=blockIdx.x*blockDim.x+threadIdx.x; unsigned nth=gridDim.x*blockDim.x;
  uint64_t rng=seed*0x2545F4914F6CDD1Dull ^ (batch*0x9E3779B97F4A7C15ull) ^ ((uint64_t)tid*0xD1B54A32D192ED03ull);
  unsigned long long ntri=0,nbad=0;
  for(unsigned e=tid;e<nc;e+=nth){ uint4 cc4=C[e]; const OC&o=ocs[cc4.x]; uint32_t Q6=cc4.y, u=cc4.z;
    uint32_t Q17=o.Q15+rotl(rotr(Q6-o.Q5,17)-o.kap,9);
    uint32_t k30=c.c30+o.Q3+F(Q6,o.Q5,o.Q4);
    if((Q17&o.Zm)!=o.Q17b || ((k30^o.T28)&~o.Mg)!=0){ nbad++; continue; }
    uint32_t q8,q9,q24; phi4(c,o.T28,o.c31p,o.Q4,o.Q5,Q6,u,&q8,&q9,&q24);
    Tri tr={Q6,q9,q8,o.Q15,Q17,o.Q18,q24};
    uint32_t seen[48]; int ns=0;
    for(int smp=0;smp<96 && ns<48;smp++){ uint32_t x=(uint32_t)sm(&rng),a1,b1; uint64_t v=md((int64_t)fold(phi3(c,tr,x,&a1,&b1))-(int64_t)mulN(c.lam3,x));
      int dup=0; for(int k=0;k<ns;k++) if(seen[k]==(uint32_t)v){dup=1;break;} if(dup) continue; seen[ns++]=(uint32_t)v;
      uint32_t xs[16]; int nxs=solve3(c,md(-(int64_t)v),xs);
      for(int t=0;t<nxs;t++){ uint32_t Q10=xs[t],Q14,Q21; if(phi3(c,tr,Q10,&Q14,&Q21)!=0) continue;
        ntri++;
        uint32_t L18=rotr(o.Q18-Q17,14)-Q14-(Q17&o.Q15)-K[18]; uint32_t R18=rotr(0u-Q10,22)-Q6-F(Q10,q9,q8)-K[11];
        if(L18==R18){ unsigned h=atomicAdd(nhit,1u); if(h<hitcap){ hits[h].Q15=o.Q15; hits[h].Q18=o.Q18; hits[h].Q17b=o.Q17b; hits[h].Q6=Q6; hits[h].u=u; hits[h].Q10=Q10; } } } } }
  if(ntri) atomicAdd(&stats[S_TRI],ntri); if(nbad) atomicAdd(&stats[S_BAD],nbad); }

// ---------------- host setup ----------------
static int64_t egcd(int64_t a,int64_t b,int64_t*x,int64_t*y){ if(!b){*x=1;*y=0;return a;} int64_t x1,y1; int64_t g=egcd(b,a%b,&x1,&y1); *x=y1; *y=x1-(a/b)*y1; return g; }
static uint64_t inv(uint64_t a){ int64_t x,y; int64_t g=egcd((int64_t)a,(int64_t)N,&x,&y); if(g!=1) return 0; return md(x); }
static void setup(int z15,int z18,int Kc,int mgmax){
  static const uint32_t K[32]={0xD76AA478,0xE8C7B756,0x242070DB,0xC1BDCEEE,0xF57C0FAF,0x4787C62A,
   0xA8304613,0xFD469501,0x698098D8,0x8B44F7AF,0xFFFF5BB1,0x895CD7BE,0x6B901122,0xFD987193,
   0xA679438E,0x49B40821,0xF61E2562,0xC040B340,0x265E5A51,0xE9B6C7AA,0xD62F105D,0x02441453,
   0xD8A1E681,0xE7D3FBC8,0x21E1CDE6,0xC33707D6,0xF4D50D87,0x455A14ED,0xA9E3E905,0xFCEFA3F8,
   0x676F02D9,0x8D2A4C8A};
  memcpy(hc.K,K,sizeof K); hc.z15=z15; hc.z18=z18; hc.mgmax=mgmax;
  hc.c30=rotr(T30-T29,14)+1u-K[30]+K[7]; hc.c32=rotr(T32-T31,4)-(T31^T30^T29)-K32;
  uint64_t lam4=md((int64_t)pw(8)-(int64_t)pw(14)-(int64_t)pw(20)-(int64_t)pw(22)); hc.lam4i=inv(lam4);
  { uint64_t A1=md((int64_t)1+(int64_t)pw(21)-(int64_t)pw(27)), A2=md((int64_t)pw(28)-(int64_t)pw(2));
    hc.B1=mulN(md(-(int64_t)A1),hc.lam4i); hc.B2=mulN(md(-(int64_t)A2),hc.lam4i);
    // self-check of the linear form against beta4 on random inputs
    uint64_t s=5; int bad=0; for(int i=0;i<100000;i++){ uint32_t Q4=sm(&s),Q5=sm(&s),Q6=sm(&s);
      uint32_t tq=sm(&s), tc=rotr(T31-T30,20)-G(T30,T29,tq)-K[31]; uint64_t ref=mulN(md(-(int64_t)beta4(hc,tq,tc,Q4,Q5,Q6)),hc.lam4i);
      uint64_t b0=fold(mulN(md(-(int64_t)beta4(hc,tq,tc,Q4,Q5,0u)),hc.lam4i)+N-mulN(hc.B2,(uint64_t)Q5));
      uint64_t lin=fold(b0+mulN(hc.B1,Q6)+mulN(hc.B2,(uint64_t)(Q6|Q5))); if(lin!=ref) bad++; }
    fprintf(stderr,"linear-form check: %d mismatches of 100000\n",bad); }
  { uint64_t s=777; static uint64_t v[4096]; static long cn[4096]; int nv=0;
    for(int i=0;i<4000;i++){ uint32_t Q4=sm(&s),Q5=sm(&s),Q6=sm(&s); uint32_t tq=sm(&s), tc=rotr(T31-T30,20)-G(T30,T29,tq)-K[31]; uint64_t b=beta4(hc,tq,tc,Q4,Q5,Q6);
      for(int j=0;j<250;j++){ uint32_t u=sm(&s),x,y,z; uint64_t ph=fold(phi4(hc,tq,tc,Q4,Q5,Q6,u,&x,&y,&z)); uint64_t nu=md((int64_t)ph-(int64_t)mulN(lam4,u)-(int64_t)b);
        int k; for(k=0;k<nv;k++) if(v[k]==nu){cn[k]++;break;} if(k==nv && nv<4096){v[nv]=nu;cn[nv]=1;nv++;} } }
    hc.NW=0; while(hc.NW<Kc && hc.NW<nv && hc.NW<64){ int bi=-1; long bc=-1; for(int k=0;k<nv;k++) if(cn[k]>bc){bc=cn[k];bi=k;} hc.W4[hc.NW]=mulN(v[bi],hc.lam4i); hc.W32[hc.NW]=(uint32_t)hc.W4[hc.NW]; hc.NW++; cn[bi]=-2; } }
  { uint64_t s=99; static uint64_t v[1<<14]; static long cn[1<<14]; int nv=0;
    for(int i=0;i<200;i++){ Tri t={(uint32_t)sm(&s),(uint32_t)sm(&s),(uint32_t)sm(&s),(uint32_t)sm(&s),(uint32_t)sm(&s),(uint32_t)sm(&s),(uint32_t)sm(&s)};
      for(int j=0;j<200;j++){ uint32_t x=sm(&s),a,b; uint64_t d=md((int64_t)fold(phi3(hc,t,x+1,&a,&b))-(int64_t)fold(phi3(hc,t,x,&a,&b)));
        int k; for(k=0;k<nv;k++) if(v[k]==d){cn[k]++;break;} if(k==nv && nv<(1<<14)){v[nv]=d;cn[nv]=1;nv++;} } }
    int bi=0; for(int k=1;k<nv;k++) if(cn[k]>cn[bi]) bi=k; hc.lam3=v[bi];
    int64_t x,y; hc.lam3g=(uint64_t)egcd((int64_t)hc.lam3,(int64_t)N,&x,&y); uint64_t Ng=N/hc.lam3g; int64_t xi,yi; egcd((int64_t)((hc.lam3/hc.lam3g)%Ng),(int64_t)Ng,&xi,&yi); hc.lam3r=(uint64_t)(((xi%(int64_t)Ng)+(int64_t)Ng)%(int64_t)Ng); }
  fprintf(stderr,"setup N33: mgmax=%d c32=%08x NW=%d lam4i=%08lx lam3=%08lx g=%lu z15=%d z18=%d\n",hc.mgmax,hc.c32,hc.NW,(unsigned long)hc.lam4i,(unsigned long)hc.lam3,(unsigned long)hc.lam3g,z15,z18); }
// full verification on host (N33): rebuild register vector Q-4..Q32, check all equations of steps 16..32,
// independent forward run of 33 MD5 steps from the standard IV, emit block
static const int S1v[16]={7,12,17,22,7,12,17,22,7,12,17,22,7,12,17,22}; static const int S2v[16]={5,9,14,20,5,9,14,20,5,9,14,20,5,9,14,20};
static uint32_t build_qx(const Hit&h,uint32_t*Qx,uint32_t*blk){
  const uint32_t*K=hc.K; TT tt=tconst(hc,h.Q15,h.Q17b,h.Q18); uint32_t Q[6]; seq6(hc,tt.L29c,h.Q15,h.Q17b,h.Q18,Q);
  uint32_t kap=1u-h.Q15-K[17]+Q[2]+F(Q[5],Q[4],Q[3])+K[6]; uint32_t Q17=h.Q15+rotl(rotr(h.Q6-Q[5],17)-kap,9);
  uint32_t q8,q9,q24; phi4(hc,tt.T28,tt.c31p,Q[4],Q[5],h.Q6,h.u,&q8,&q9,&q24); Tri tr={h.Q6,q9,q8,h.Q15,Q17,h.Q18,q24}; uint32_t Q14,Q21; phi3(hc,tr,h.Q10,&Q14,&Q21);
  uint32_t Qv[29]={Q[0],Q[1],Q[2],Q[3],Q[4],Q[5],h.Q6,h.Q6,q8,q9,h.Q10,0,ONES,ONES,Q14,h.Q15,h.Q15,Q17,h.Q18,ONES,ONES,Q21,ONES,ONES,q24,ONES,ONES,h.u,tt.T28};
  Qx[0]=A0;Qx[1]=D0;Qx[2]=C0;Qx[3]=B0; for(int i=0;i<29;i++) Qx[i+4]=Qv[i]; Qx[33]=T29;Qx[34]=T30;Qx[35]=T31;Qx[36]=T32;
  uint32_t vm=0; for(int t=16;t<32;t++){ int g=(5*t+1)%16;
    uint32_t w1=rotr(Qx[g+4]-Qx[g+3],S1v[g])-Qx[g]-F(Qx[g+3],Qx[g+2],Qx[g+1])-K[g];
    uint32_t w2=rotr(Qx[t+4]-Qx[t+3],S2v[t-16])-Qx[t]-G(Qx[t+3],Qx[t+2],Qx[t+1])-K[t]; if(w1!=w2) vm|=1u<<(t-16); }
  { uint32_t w1=rotr(Qx[5+4]-Qx[5+3],S1v[5])-Qx[5]-F(Qx[5+3],Qx[5+2],Qx[5+1])-K[5];            // step 32: round 3, W5, s=4
    uint32_t w3=rotr(Qx[36]-Qx[35],4)-Qx[32]-(Qx[35]^Qx[34]^Qx[33])-K32; if(w1!=w3) vm|=1u<<16; }
  for(int g=0;g<16;g++) blk[g]=rotr(Qx[g+4]-Qx[g+3],S1v[g])-Qx[g]-F(Qx[g+3],Qx[g+2],Qx[g+1])-K[g];
  return vm; }
static int fwd33(const uint32_t*W){ static const uint32_t KK32=K32; const uint32_t*K=hc.K; uint32_t a=A0,b=B0,c=C0,d=D0;
  for(int t=0;t<33;t++){ uint32_t f; int g,s; uint32_t kt=t<32?K[t]:KK32;
    if(t<16){ f=(b&c)|(~b&d); g=t; s=S1v[t]; } else if(t<32){ f=(b&d)|(c&~d); g=(5*t+1)%16; s=S2v[t-16]; } else { f=b^c^d; g=(3*t+5)%16; s=4; }
    uint32_t nb=b+rotl(a+f+kt+W[g],s); a=d; d=c; c=b; b=nb; }
  return a==T29 && b==T32 && c==T31 && d==T30; }
static void emit_hit(const Hit&h){
  uint32_t Qx[37], blk[16]; uint32_t vm=build_qx(h,Qx,blk); int fw=fwd33(blk);
  printf("HIT viol=%05x fwd33=%d Q=",vm,fw); for(int i=4;i<33;i++) printf("%08x",Qx[i]); printf(" block=");
  for(int g=0;g<16;g++) for(int b=0;b<4;b++) printf("%02x",(blk[g]>>(8*b))&0xff);
  printf("\n"); fflush(stdout); }

#ifndef NO_MAIN
int main(int argc,char**argv){
  if(argc<7){ fprintf(stderr,"usage: d1gpu2 seed batch_start batches iters grid block [z15 z18 K maxseconds]\n"); return 2; }
  uint64_t seed=strtoull(argv[1],0,10); unsigned long long b0=strtoull(argv[2],0,10), nb=strtoull(argv[3],0,10);
  int iters=atoi(argv[4]); unsigned grid=atoi(argv[5]), block=atoi(argv[6]);
  int z15=argc>7?atoi(argv[7]):3, z18=argc>8?atoi(argv[8]):4, Kc=argc>9?atoi(argv[9]):48; double maxs=argc>10?atof(argv[10]):1e18; int mgmax=argc>11?atoi(argv[11]):12;
  setup(z15,z18,Kc,mgmax);
  unsigned ocap=1u<<20, pcap=1u<<28, hitcap=1024;
  OC*ocs; unsigned*on; uint2*PA; uint2*PB; unsigned*pna; unsigned*pnb; unsigned long long*stats; Hit*hits; unsigned*nhit; uint2*QB; unsigned*qbn; uint4*CB; unsigned*cbn; unsigned qcap=1u<<28, ccap=1u<<22;
#ifdef EMU
  ocs=(OC*)malloc(sizeof(OC)*ocap); on=(unsigned*)calloc(1,4); pcap=1u<<24; PA=(uint2*)malloc(sizeof(uint2)*pcap); PB=(uint2*)malloc(sizeof(uint2)*pcap);
  pna=(unsigned*)calloc(1,4); pnb=(unsigned*)calloc(1,4); stats=(unsigned long long*)calloc(S_N,8); hits=(Hit*)calloc(hitcap,sizeof(Hit)); nhit=(unsigned*)calloc(1,4);
  qcap=1u<<24; QB=(uint2*)malloc(sizeof(uint2)*qcap); qbn=(unsigned*)calloc(1,4); CB=(uint4*)malloc(sizeof(uint4)*ccap); cbn=(unsigned*)calloc(1,4);
#define LAUNCH(KER,...) do{ blockDim.x=block; gridDim.x=grid; for(unsigned bx=0;bx<grid;bx++) for(unsigned tx=0;tx<block;tx++){ blockIdx.x=bx; threadIdx.x=tx; KER(__VA_ARGS__); } }while(0)
#define GET(dst,src,n) memcpy(dst,src,n)
#define SET0(p,n) memset(p,0,n)
#else
  cudaMemcpyToSymbol(cc,&hc,sizeof(Cst));
  cudaMalloc(&ocs,sizeof(OC)*ocap); cudaMalloc(&on,4); cudaMalloc(&PA,sizeof(uint2)*pcap); cudaMalloc(&PB,sizeof(uint2)*pcap);
  cudaMalloc(&pna,4); cudaMalloc(&pnb,4); cudaMalloc(&stats,8*S_N); cudaMalloc(&hits,sizeof(Hit)*hitcap); cudaMalloc(&nhit,4);
  cudaMemset(stats,0,8*S_N); cudaMemset(nhit,0,4);
  cudaMalloc(&QB,sizeof(uint2)*qcap); cudaMalloc(&qbn,4); cudaMalloc(&CB,sizeof(uint4)*ccap); cudaMalloc(&cbn,4);
#define LAUNCH(KER,...) KER<<<grid,block>>>(__VA_ARGS__)
#define GET(dst,src,n) cudaMemcpy(dst,src,n,cudaMemcpyDeviceToHost)
#define SET0(p,n) cudaMemset(p,0,n)
#endif
  unsigned long long hs[S_N]={0}; unsigned hn=0, reported=0; double tph[6]={0,0,0,0,0,0}; unsigned long long q6tot=0; struct timespec t0,t1; clock_gettime(CLOCK_MONOTONIC,&t0);
  for(unsigned long long b=b0;b<b0+nb;b++){
    struct timespec pa,pb; int prof=getenv("PROFILE")!=0;
#ifdef EMU
#define SYNC()
#else
#define SYNC() cudaDeviceSynchronize()
#endif
#define TIC() do{ if(prof){ SYNC(); clock_gettime(CLOCK_MONOTONIC,&pa);} }while(0)
#define TOC(slot) do{ if(prof){ SYNC(); clock_gettime(CLOCK_MONOTONIC,&pb); tph[slot]+=(pb.tv_sec-pa.tv_sec)+1e-9*(pb.tv_nsec-pa.tv_nsec);} }while(0)
    TIC(); SET0(on,4); LAUNCH(k_gen,seed,b,iters,ocs,on,ocap,stats); unsigned no; GET(&no,on,4); if(no>ocap) no=ocap; TOC(0);
    TIC(); LAUNCH(k_can,ocs,no,stats); TOC(5);
    TIC(); LAUNCH(k_init,no,ocs,PA,pna); unsigned np; GET(&np,pna,4);
    uint2*cur=PA,*nxt=PB; unsigned*cn=pna,*nn=pnb; unsigned long long parts=np;
    for(int j=0;j<SPLIT;j++){ SET0(nn,4); LAUNCH(k_level,j,ocs,cur,np,nxt,nn,pcap,stats); GET(&np,nn,4); if(np>pcap) np=pcap; parts+=np; uint2*t=cur; cur=nxt; nxt=t; unsigned*tt=cn; cn=nn; nn=tt; }
    TOC(1); TIC();
    unsigned nqb=np; TOC(2); TIC();
    SET0(cbn,4); LAUNCH(k_check,ocs,cur,nqb,CB,cbn,ccap,stats); unsigned ncb; GET(&ncb,cbn,4); if(ncb>ccap) ncb=ccap; TOC(3); TIC();
    LAUNCH(k_tri,seed,b,ocs,CB,ncb,stats,hits,nhit,hitcap); TOC(4);
    if(prof && (b-b0)%8==7) { printf("PROFILE gen=%.3fs can=%.3fs bfs=%.3fs check=%.3fs tri=%.3fs\n",tph[0],tph[5],tph[1],tph[3],tph[4]); }
#ifndef EMU
    cudaError_t e=cudaDeviceSynchronize(); if(e!=cudaSuccess){ fprintf(stderr,"CUDA error %s\n",cudaGetErrorString(e)); return 1; }
#endif
    GET(hs,stats,8*S_N); GET(&hn,nhit,4); hs[S_PART]+=parts; q6tot+=nqb; hs[S_Q6]=q6tot;
    clock_gettime(CLOCK_MONOTONIC,&t1); double dt=(t1.tv_sec-t0.tv_sec)+1e-9*(t1.tv_nsec-t0.tv_nsec);
    if(hn>reported){ Hit hh[1024]; unsigned n2=hn<hitcap?hn:hitcap; GET(hh,hits,sizeof(Hit)*n2); for(unsigned k=reported;k<n2;k++) emit_hit(hh[k]); reported=n2; }
    if((b-b0)%16==15 || b==b0+nb-1 || hn){ printf("batch=%llu t=%.1fs gen=%llu out=%llu reach=%llu subtasks=%u q6=%llu cons=%llu tri=%llu bad=%llu ovf=%llu hits=%u  tri/s=%.0f\n",b,dt,hs[S_GEN],hs[S_OUT],hs[S_REACH],np,hs[S_Q6],hs[S_CONS],hs[S_TRI],hs[S_BAD],hs[S_OVF],hn,hs[S_TRI]/dt); fflush(stdout); }
    if(hn>0 && getenv("STOP_ON_HIT")) break;
    if(dt>maxs) break; }
  return 0; }
#endif
