// z29.c — zero-residual N29 construction with a direct (carry-noise) solver for the 5-block (Discovery, 2026-09-25).
// Task: MD5 compression, steps 0..28, standard IV, raw block, state before feed-forward = target (A,B,C,D).
// Design (padm8 ZEROCHK, s4/n29_cold_3): Q7=0 Q8=~0 Q12=0 Q13=~0 Q15=0 Q16=~0 Q18=Q19=Q20=~0 Q22=Q23=~0.
// Order: C19->Q0, C16->Q1 (constants), Q2 free, C26->Q3, C23->Q4, C20->Q5, C27->Q24 (condition (R^T25)&~(T26^T25)=0,
// bits of Q24 on m=T26^T25 fixed, the rest free), C24->Q9, C28->Q10, 5-block in Q14 (->Q21,Q11,Q17,Q6), last equation C17.
// The 5-block is solved directly: mod N=2^32-1 the chain is affine in Q14 (lam*q+beta) up to carry noise nu; the most
// frequent nu values (sampled with planted instances at start) give candidates q = (-nu-beta)/lam (gcd(lam,N)=3 handled),
// each checked exactly. Every solution is recomputed forward (29 steps) against the target.
// Usage: z29 A B C D seed seconds [tablesize] [samples]
#ifndef _POSIX_C_SOURCE
#define _POSIX_C_SOURCE 200809L
#endif
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
static inline uint32_t rotl(uint32_t x,int s){ return (x<<s)|(x>>(32-s)); }
static inline uint32_t rotr(uint32_t x,int s){ return (x>>s)|(x<<(32-s)); }
#define F(x,y,z) (((x)&(y))|(~(x)&(z)))
#define G(x,y,z) (((z)&(x))|(~(z)&(y)))
static const uint32_t K[29]={0xD76AA478,0xE8C7B756,0x242070DB,0xC1BDCEEE,0xF57C0FAF,0x4787C62A,0xA8304613,0xFD469501,
 0x698098D8,0x8B44F7AF,0xFFFF5BB1,0x895CD7BE,0x6B901122,0xFD987193,0xA679438E,0x49B40821,0xF61E2562,0xC040B340,
 0x265E5A51,0xE9B6C7AA,0xD62F105D,0x02441453,0xD8A1E681,0xE7D3FBC8,0x21E1CDE6,0xC33707D6,0xF4D50D87,0x455A14ED,0xA9E3E905};
static const int S[29]={7,12,17,22,7,12,17,22,7,12,17,22,7,12,17,22,5,9,14,20,5,9,14,20,5,9,14,20,5};
static const uint32_t IVA=0x67452301u, IVB=0xEFCDAB89u, IVC=0x98BADCFEu, IVD=0x10325476u;
static const uint64_t NN=0xFFFFFFFFull;
static uint64_t P2[33];
static inline uint64_t md(int64_t a){ int64_t r=a%(int64_t)NN; if(r<0) r+=NN; return (uint64_t)r; }
static inline uint64_t mulN(uint64_t a,uint64_t b){ return (uint64_t)(((unsigned __int128)a*b)%NN); }
static inline uint64_t rrN(int64_t x,int s){ return mulN(md(x),P2[32-s]); }
static inline uint64_t rlN(int64_t x,int s){ return mulN(md(x),P2[s]); }
static uint64_t sm_s;
static inline uint64_t sm(void){ uint64_t z=(sm_s+=0x9E3779B97F4A7C15ull); z=(z^(z>>30))*0xBF58476D1CE4E5B9ull; z=(z^(z>>27))*0x94D049BB133111EBull; return z^(z>>31); }

typedef struct { uint32_t q[40]; } st_t;   /* q[r+4] */
#define Q(s,r) ((s)->q[(r)+4])
static uint32_t T25,T26,T27,T28;
static inline uint32_t Wt(const st_t*s,int t){ uint32_t x=Q(s,t-1),y=Q(s,t-2),z=Q(s,t-3); uint32_t f= t<16? F(x,y,z) : G(x,y,z);
  return rotr(Q(s,t)-Q(s,t-1),S[t])-Q(s,t-4)-f-K[t]; }
static inline uint32_t fw(const st_t*s,int t,uint32_t w){ uint32_t x=Q(s,t-1),y=Q(s,t-2),z=Q(s,t-3); uint32_t f= t<16? F(x,y,z) : G(x,y,z);
  return Q(s,t-1)+rotl(Q(s,t-4)+f+K[t]+w,S[t]); }
static void base(st_t*s){ memset(s,0,sizeof *s); Q(s,-4)=IVA; Q(s,-1)=IVB; Q(s,-2)=IVC; Q(s,-3)=IVD;
  Q(s,25)=T25; Q(s,26)=T26; Q(s,27)=T27; Q(s,28)=T28;
  Q(s,7)=0; Q(s,8)=~0u; Q(s,12)=0; Q(s,13)=~0u; Q(s,15)=0; Q(s,16)=~0u; Q(s,18)=~0u; Q(s,19)=~0u; Q(s,20)=~0u; Q(s,22)=~0u; Q(s,23)=~0u;
  Q(s,0)=fw(s,0,1u-K[19]);          /* C19: w19 = 1-K19 */
  Q(s,1)=fw(s,1,~0u-K[16]); }        /* C16: w16 = -1-K16 */
static inline int outer(st_t*s,uint32_t q2,uint32_t*R,uint32_t*m){
  Q(s,2)=q2;
  Q(s,3)=fw(s,3,rotr(T26-T25,S[26])+1u-T25-K[26]);
  Q(s,4)=fw(s,4,2u-K[23]);
  Q(s,5)=fw(s,5,2u-K[20]);
  uint32_t w8=~0u-Q(s,4)-Q(s,5)-K[8];
  *R=rotr(T27-T26,S[27])+1u-K[27]-w8; *m=T26^T25;
  return ((*R^T25)&~*m)==0; }
static inline void setq24(st_t*s,uint32_t R,uint32_t m,uint32_t fr){
  Q(s,24)=(~(R^T26)&m)|(fr&~m);
  uint32_t w24=rotr(Q(s,24)+1u,S[24])+2u-K[24];
  Q(s,9)=rotl(w24+Q(s,5)+K[9],S[9])-1u;
  uint32_t w28=rotr(T28-T27,S[28])-Q(s,24)-G(T27,T26,T25)-K[28];
  Q(s,10)=~0u-Q(s,9)-K[13]-w28; }
static inline uint32_t ftrue(st_t*s,uint32_t q){   /* sets Q14,Q21,Q11,Q17,Q6; returns W17 - W6 */
  Q(s,14)=q;
  Q(s,21)=rotr(T25-Q(s,24),S[25])-Q(s,24)-K[25]-rotr(q+1u,S[14])+Q(s,10)+K[14];
  Q(s,11)=rotr(0u-q,S[15])-q-K[15]-rotr(~Q(s,21),S[22])-1u+Q(s,21)+K[22];
  uint32_t t=rotr(Q(s,11)-Q(s,10),S[11])-(Q(s,9)|~Q(s,10))-K[11]+q-1u+K[18];
  Q(s,17)=~rotl(t,S[18]);
  Q(s,6)=rotr(Q(s,10)-Q(s,9),S[10])-Q(s,9)-K[10]-rotr(Q(s,21)+1u,S[21])+Q(s,17)-1u+K[21];
  return Wt(s,17)-Wt(s,6); }
static inline uint64_t fideal(const st_t*s,uint64_t q){
  int64_t q24=Q(s,24), q10=Q(s,10), q9=Q(s,9);
  uint64_t q21=md((int64_t)rrN((int64_t)T25-q24,S[25])-q24-(int64_t)K[25]-(int64_t)rrN((int64_t)q+1,S[14])+q10+(int64_t)K[14]);
  uint64_t q11=md((int64_t)rrN(-(int64_t)q,S[15])-(int64_t)q-(int64_t)K[15]-(int64_t)rrN(-(int64_t)q21-1,S[22])-1+(int64_t)q21+(int64_t)K[22]);
  uint64_t t=md((int64_t)rrN((int64_t)q11-q10,S[11])-(int64_t)(uint32_t)(Q(s,9)|~Q(s,10))-(int64_t)K[11]+(int64_t)q-1+(int64_t)K[18]);
  uint64_t q17=md(-1-(int64_t)rlN((int64_t)t,S[18]));
  uint64_t q6=md((int64_t)rrN(q10-q9,S[10])-q9-(int64_t)K[10]-(int64_t)rrN((int64_t)q21+1,S[21])+(int64_t)q17-1+(int64_t)K[21]);
  int64_t w17=(int64_t)rrN((int64_t)q17+1,S[17])+1-(int64_t)q-(int64_t)K[17];
  uint32_t fq=F(Q(s,5),Q(s,4),Q(s,3));
  int64_t w6=(int64_t)rrN((int64_t)q6-(int64_t)Q(s,5),S[6])-(int64_t)Q(s,2)-(int64_t)fq-(int64_t)K[6];
  return md(w17-w6); }
/* table of noise values */
typedef struct { uint64_t v; uint32_t c; } nv_t;
static int cmpv(const void*a,const void*b){ uint64_t x=((const nv_t*)a)->v, y=((const nv_t*)b)->v; return x<y?-1:x>y; }
static int cmpc(const void*a,const void*b){ uint32_t x=((const nv_t*)a)->c, y=((const nv_t*)b)->c; return x>y?-1:x<y; }
static uint64_t modinv(uint64_t a,uint64_t m){ int64_t t=0,nt=1; int64_t r=(int64_t)m,nr=(int64_t)(a%m); while(nr){ int64_t q=r/nr, tmp; tmp=t-q*nt; t=nt; nt=tmp; tmp=r-q*nr; r=nr; nr=tmp; } if(r!=1) return 0; if(t<0) t+=(int64_t)m; return (uint64_t)t; }
static void forward_check(const st_t*s,uint32_t*M,int*ok){
  for(int j=0;j<16;j++) M[j]=Wt(s,j);
  uint32_t a=IVA,b=IVB,c=IVC,d=IVD;
  for(int t=0;t<29;t++){ uint32_t f,g; if(t<16){ f=F(b,c,d); g=t; } else { f=G(b,c,d); g=(5*t+1)%16; }
    uint32_t tmp=d; d=c; c=b; b=b+rotl(a+f+K[t]+M[g],S[t]); a=tmp; }
  *ok = (a==T25 && b==T28 && c==T27 && d==T26); }
int main(int argc,char**argv){
  if(argc<7){ fprintf(stderr,"usage: z29 A B C D seed seconds [tablesize] [samples]\n"); return 2; }
  uint32_t A=strtoul(argv[1],0,16),B=strtoul(argv[2],0,16),C=strtoul(argv[3],0,16),D=strtoul(argv[4],0,16);
  T25=A; T26=D; T27=C; T28=B; sm_s=strtoull(argv[5],0,10); double secs=atof(argv[6]);
  int TS=argc>7?atoi(argv[7]):1024; long NS=argc>8?atol(argv[8]):(1L<<18);
  P2[0]=1; for(int k=1;k<=32;k++) P2[k]=(P2[k-1]*2)%NN;
  struct timespec t0,t1; clock_gettime(CLOCK_MONOTONIC,&t0);
  /* sample noise table with planted instances */
  nv_t*sam=malloc(sizeof(nv_t)*NS); st_t s; uint64_t lam=0;
  for(long i=0;i<NS;i++){ base(&s); uint32_t R,m; outer(&s,(uint32_t)sm(),&R,&m); setq24(&s,R,m,(uint32_t)sm()); uint32_t qs=(uint32_t)sm();
    uint32_t r0=ftrue(&s,qs); uint64_t b0=fideal(&s,0); if(!lam) lam=md((int64_t)fideal(&s,1)-(int64_t)b0);
    uint64_t ideal=md((int64_t)mulN(lam,qs%NN)+(int64_t)b0); sam[i].v=md((int64_t)(r0%NN)-(int64_t)ideal); sam[i].c=1; }
  qsort(sam,NS,sizeof(nv_t),cmpv); long nd=0; for(long i=0;i<NS;i++){ if(nd>0 && sam[nd-1].v==sam[i].v) sam[nd-1].c++; else sam[nd++]=sam[i]; }
  qsort(sam,nd,sizeof(nv_t),cmpc); if(TS>nd) TS=(int)nd; long cov=0; for(int i=0;i<TS;i++) cov+=sam[i].c;
  uint64_t g=3, N3=NN/3, lam3=lam/3, inv3=modinv(lam3%N3,N3);
  clock_gettime(CLOCK_MONOTONIC,&t1);
  printf("# table: samples=%ld distinct=%ld top%d covers %.4f lam=%08llx gcd3 inv=%08llx  (%.2f s)\n",NS,nd,TS,(double)cov/NS,(unsigned long long)lam,(unsigned long long)inv3,
    (t1.tv_sec-t0.tv_sec)+1e-9*(t1.tv_nsec-t0.tv_nsec));
  fflush(stdout);
  long q2tries=0, condhits=0, inst=0, cands=0, sols=0, verified=0; int printed=0;
  for(;;){
    clock_gettime(CLOCK_MONOTONIC,&t1); double el=(t1.tv_sec-t0.tv_sec)+1e-9*(t1.tv_nsec-t0.tv_nsec); if(el>secs) break;
    for(int rep=0;rep<65536;rep++){
      base(&s); uint32_t R,m; q2tries++;
      if(!outer(&s,(uint32_t)sm(),&R,&m)) continue;
      condhits++;
      for(int k=0;k<64;k++){ st_t s2=s; setq24(&s2,R,m,(uint32_t)sm()); inst++;
        uint64_t b0=fideal(&s2,0);
        for(int i=0;i<TS;i++){ uint64_t c=md(-(int64_t)sam[i].v-(int64_t)b0); if(c%g) continue;
          uint64_t q0=mulN((c/g)%N3,inv3)%N3;
          for(int kk=0;kk<3;kk++){ uint64_t q=q0+kk*N3; if(q>=NN) continue;
            for(int alt=0;alt<(q==0?2:1);alt++){ uint32_t qq= alt? 0xFFFFFFFFu : (uint32_t)q; cands++;
              if(ftrue(&s2,qq)==0){ sols++; uint32_t M[16]; int ok; forward_check(&s2,M,&ok); if(ok) verified++;
                if(printed<5){ printed++; clock_gettime(CLOCK_MONOTONIC,&t1);
                  printf("%s t=%.3fs q2tries=%ld Q2=%08x Q24=%08x Q14=%08x block=",ok?"HIT":"BAD",(t1.tv_sec-t0.tv_sec)+1e-9*(t1.tv_nsec-t0.tv_nsec),q2tries,Q(&s2,2),Q(&s2,24),qq);
                  for(int j=0;j<16;j++) for(int b=0;b<4;b++) printf("%02x",(M[j]>>(8*b))&0xff);
                  printf("\n"); fflush(stdout); }
                if(ok && getenv("FIRST")){ clock_gettime(CLOCK_MONOTONIC,&t1); printf("# first verified preimage after %.3fs q2tries=%ld\n",(t1.tv_sec-t0.tv_sec)+1e-9*(t1.tv_nsec-t0.tv_nsec),q2tries); return 0; } } } } } } }
  }
  clock_gettime(CLOCK_MONOTONIC,&t1); double el=(t1.tv_sec-t0.tv_sec)+1e-9*(t1.tv_nsec-t0.tv_nsec);
  printf("# done %.2fs q2tries=%ld condhits=%ld instances=%ld candidates=%ld solutions=%ld verified=%ld  (%.1f verified preimages/s)\n",el,q2tries,condhits,inst,cands,sols,verified,verified/el);
  return 0; }
