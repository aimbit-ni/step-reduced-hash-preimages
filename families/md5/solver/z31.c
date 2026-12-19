// z31.c — zero-residual N31 construction with two muxes (Discovery, 2026-09-25).
// Task: MD5 compression, steps 0..30, standard IV, raw block, state before feed-forward = target (A,B,C,D).
// Design (s8, padm8 ZEROCHK+ABSMODE): Q1=Q0 Q12=Q13=~0 Q16=Q15 Q19=Q20=~0 Q22=Q23=~0 Q25=Q26; targets Q27=A Q28=D Q29=C Q30=B.
// Outer: Q0,Q26 free -> Q15 (C16), Q2 (C29), Q3 (C26), Q4 (C23); Q18 free with the C19 condition ((v^Q18)&Q15)==0, the Q17 bits
// under Q15 free -> Q5 (C20), Q6 (C17), Q7 (C30), Q8 (C27). 6-block in (Q9,Q10): Q24 (C24), Q11 (C28), Q21 (C21), Q14 (C22);
// left C25 and C18. Mux 2 F(Q9,Q8,Q7) = Q7^(Q9&D), D = Q8^Q7 is outer: outer states are filtered to wt(D) <= KMAX and
// g = Q9&D is guessed (all submasks of D); a guess only shifts the constant of the linear system. Mux 1 F(Q10,Q9,Q8) in C18
// is absorbed as Q8 (variant 0) or Q9 (variant 1). The 2x2 system mod N = 2^32-1 has det with gcd 5: solved mod N/5, the
// mod-5 part by a lookup of the solution line, combined by CRT. Candidates whose Q9 does not match the guess are dropped before
// any exact computation; the rest are recomputed exactly (TRUE C25, C18 with absorbed mux, then TRUE C18) and run forward.
// v3: Q17 free bits enumerated (no duplicate outer states), exact check without state copies, unique-hit count.
// v2: class-sorted noise table (only mod-5-consistent classes are scanned), 64-bit modular products; v1 kept as z31_v1.c.
// Usage: z31 A B C D seed seconds [tablesize] [samples] [kmax]   (env FIRST=1: stop at the first verified preimage)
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
static const uint32_t K[31]={0xD76AA478,0xE8C7B756,0x242070DB,0xC1BDCEEE,0xF57C0FAF,0x4787C62A,0xA8304613,0xFD469501,
 0x698098D8,0x8B44F7AF,0xFFFF5BB1,0x895CD7BE,0x6B901122,0xFD987193,0xA679438E,0x49B40821,0xF61E2562,0xC040B340,
 0x265E5A51,0xE9B6C7AA,0xD62F105D,0x02441453,0xD8A1E681,0xE7D3FBC8,0x21E1CDE6,0xC33707D6,0xF4D50D87,0x455A14ED,0xA9E3E905,
 0xFCEFA3F8,0x676F02D9};
static const int S[31]={7,12,17,22,7,12,17,22,7,12,17,22,7,12,17,22,5,9,14,20,5,9,14,20,5,9,14,20,5,9,14};
static const uint32_t IVA=0x67452301u, IVB=0xEFCDAB89u, IVC=0x98BADCFEu, IVD=0x10325476u;
static const uint64_t NN=0xFFFFFFFFull, N5=0x33333333ull;
static uint64_t P2[33];
static inline uint64_t md(int64_t a){ int64_t r=a%(int64_t)NN; if(r<0) r+=NN; return (uint64_t)r; }
static inline uint64_t mulN(uint64_t a,uint64_t b,uint64_t m){ return (a*b)%m; }   /* a,b < 2^32 everywhere */
static inline uint64_t rrN(int64_t x,int s){ return mulN(md(x),P2[32-s],NN); }
static inline uint64_t rlN(int64_t x,int s){ return mulN(md(x),P2[s],NN); }
static uint64_t sm_s;
static inline uint64_t sm(void){ uint64_t z=(sm_s+=0x9E3779B97F4A7C15ull); z=(z^(z>>30))*0xBF58476D1CE4E5B9ull; z=(z^(z>>27))*0x94D049BB133111EBull; return z^(z>>31); }
typedef struct { uint32_t q[40]; } st_t;
#define Q(s,r) ((s)->q[(r)+4])
static uint32_t TA,TB,TC,TD;
static inline uint32_t Wt(const st_t*s,int t){ uint32_t x=Q(s,t-1),y=Q(s,t-2),z=Q(s,t-3); uint32_t f= t<16? F(x,y,z) : G(x,y,z);
  return rotr(Q(s,t)-Q(s,t-1),S[t])-Q(s,t-4)-f-K[t]; }
static inline uint32_t fw(const st_t*s,int t,uint32_t w){ uint32_t x=Q(s,t-1),y=Q(s,t-2),z=Q(s,t-3); uint32_t f= t<16? F(x,y,z) : G(x,y,z);
  return Q(s,t-1)+rotl(Q(s,t-4)+f+K[t]+w,S[t]); }
static uint32_t w0g,w27g,w30g;
static void outer_a(st_t*s,uint32_t q0,uint32_t q26){ memset(s,0,sizeof *s);
  Q(s,-4)=IVA; Q(s,-1)=IVB; Q(s,-2)=IVC; Q(s,-3)=IVD; Q(s,27)=TA; Q(s,28)=TD; Q(s,29)=TC; Q(s,30)=TB;
  Q(s,12)=Q(s,13)=Q(s,19)=Q(s,20)=Q(s,22)=Q(s,23)=~0u;
  Q(s,0)=Q(s,1)=q0; Q(s,25)=Q(s,26)=q26;
  Q(s,15)=Q(s,16)=1u-K[16]-Wt(s,1);                                     /* C16 */
  Q(s,2)=fw(s,2,rotr(TC-TD,S[29])-q26-G(TD,TA,q26)-K[29]);                /* C29 */
  Q(s,3)=fw(s,3,1u-q26-K[26]);                                           /* C26 */
  Q(s,4)=fw(s,4,2u-K[23]);                                               /* C23 */
  w0g=Wt(s,0); w30g=rotr(TB-TC,S[30])-q26-G(TC,TD,TA)-K[30]; w27g=rotr(TA-q26,S[27])+1u-q26-K[27]; }
static inline uint32_t outer_b(st_t*s,uint32_t q18,uint32_t q17){
  Q(s,18)=q18; Q(s,17)=q17;
  Q(s,5)=fw(s,5,0u-Q(s,15)-(q17|q18)-K[20]);                             /* C20 */
  Q(s,6)=fw(s,6,rotr(q17-Q(s,15),S[17])+1u-Q(s,15)-K[17]);               /* C17 */
  Q(s,7)=fw(s,7,w30g);                                                   /* C30 */
  Q(s,8)=fw(s,8,w27g);                                                   /* C27 */
  return Q(s,8)^Q(s,7); }
static inline void block(st_t*s,uint32_t q9,uint32_t q10){
  Q(s,9)=q9; Q(s,10)=q10;
  Q(s,24)=rotl(rotr(q9-Q(s,8),S[9])-Q(s,5)-F(Q(s,8),Q(s,7),Q(s,6))-K[9]-2u+K[24],S[24])-1u;        /* C24 */
  Q(s,11)=Q(s,24)-q9-K[13]-rotr(TD-TA,S[28])+(TA&Q(s,26))+K[28];                                  /* C28 */
  uint32_t f2=F(q9,Q(s,8),Q(s,7));
  Q(s,21)=rotl(rotr(q10-q9,S[10])-Q(s,6)-f2-K[10]+Q(s,17)-1u+K[21],S[21])-1u;                     /* C21 */
  Q(s,14)=Q(s,15)-rotl(rotr(~Q(s,21),S[22])-Q(s,18)-Q(s,21)-K[22]+Q(s,11)-1u+K[15],S[15]); }       /* C22 */
static inline void trueabs(const st_t*s,int var,uint32_t*e1,uint32_t*e2){
  *e1=Wt(s,25)-Wt(s,14);
  uint32_t fabs= var? Q(s,9) : Q(s,8);
  *e2=Wt(s,18)-(rotr(Q(s,11)-Q(s,10),S[11])-Q(s,7)-fabs-K[11]); }
static inline void ideal(const st_t*s,int var,uint64_t q9,uint64_t q10,uint64_t f2,uint64_t*e1,uint64_t*e2){
  int64_t q24=md((int64_t)rlN((int64_t)rrN((int64_t)q9-(int64_t)Q(s,8),S[9])-(int64_t)Q(s,5)-(int64_t)F(Q(s,8),Q(s,7),Q(s,6))-(int64_t)K[9]-2+(int64_t)K[24],S[24])-1);
  int64_t q11=md(q24-(int64_t)q9-(int64_t)K[13]-(int64_t)rotr(TD-TA,S[28])+(int64_t)(TA&Q(s,26))+(int64_t)K[28]);
  int64_t q21=md((int64_t)rlN((int64_t)rrN((int64_t)q10-(int64_t)q9,S[10])-(int64_t)Q(s,6)-(int64_t)f2-(int64_t)K[10]+(int64_t)Q(s,17)-1+(int64_t)K[21],S[21])-1);
  int64_t q14=md((int64_t)Q(s,15)-(int64_t)rlN((int64_t)rrN(-q21,S[22])-(int64_t)Q(s,18)-q21-(int64_t)K[22]+q11-1+(int64_t)K[15],S[15]));
  *e1=md((int64_t)rrN((int64_t)Q(s,26)-q24,S[25])-q21-q24-(int64_t)K[25]-((int64_t)rrN(q14+1,S[14])-(int64_t)q10+1-(int64_t)K[14]));
  int64_t fabs= var? (int64_t)q9 : (int64_t)Q(s,8);
  *e2=md((int64_t)rrN((int64_t)Q(s,18)-(int64_t)Q(s,17),S[18])-q14-(int64_t)(Q(s,17)&Q(s,15))-(int64_t)K[18]-((int64_t)rrN(q11-(int64_t)q10,S[11])-(int64_t)Q(s,7)-fabs-(int64_t)K[11])); }
/* outer generator: family (Q0,Q26,Q18 with the C19 condition), then random Q17 bits under Q15 */
static st_t base; static uint32_t curv,curq18,curpat; static long left=0; static long fams=0;
static void new_family(void){
  for(;;){ outer_a(&base,(uint32_t)sm(),(uint32_t)sm()); int w=__builtin_popcount(Q(&base,15)); if(w>18) continue;
    uint32_t Q15=Q(&base,15);
    for(;;){ uint32_t q18=(uint32_t)sm(); uint32_t v=rotr(~q18,S[19])-Q15-K[19]-w0g; if(((v^q18)&Q15)==0){ curq18=q18; curv=v; break; } }
    left= w>=16? (1L<<16) : (1L<<w); curpat=0; fams++; return; } }
static inline uint32_t next_outer(void){ if(left<=0){ new_family(); } left--; uint32_t Q15=Q(&base,15);   /* in place on base */
  uint32_t pat=curpat; curpat=(curpat-Q15)&Q15;   /* next submask of Q15: every pattern once per family */
  return outer_b(&base,curq18,(curv&~Q15)|pat); }
/* exact check of the absorbed system without copying the state: TRUE C25 and C18 with the absorbed mux */
static inline int check_abs(const st_t*s,int var,uint32_t q9,uint32_t q10){
  uint32_t Q5=Q(s,5),Q6=Q(s,6),Q7=Q(s,7),Q8=Q(s,8),Q15=Q(s,15),Q17=Q(s,17),Q18=Q(s,18),Q26=Q(s,26);
  uint32_t q24=rotl(rotr(q9-Q8,S[9])-Q5-F(Q8,Q7,Q6)-K[9]-2u+K[24],S[24])-1u;
  uint32_t q11=q24-q9-K[13]-rotr(TD-TA,S[28])+(TA&Q26)+K[28];
  uint32_t q21=rotl(rotr(q10-q9,S[10])-Q6-F(q9,Q8,Q7)-K[10]+Q17-1u+K[21],S[21])-1u;
  uint32_t q14=Q15-rotl(rotr(~q21,S[22])-Q18-q21-K[22]+q11-1u+K[15],S[15]);
  if((rotr(Q26-q24,S[25])-q21-q24-K[25])!=(rotr(q14+1u,S[14])-q10+1u-K[14])) return 0;          /* C25 */
  uint32_t fabs= var? q9 : Q8;
  return (rotr(Q18-Q17,S[18])-q14-(Q17&Q15)-K[18])==(rotr(q11-q10,S[11])-Q7-fabs-K[11]); }       /* C18 absorbed */
/* unique verified blocks */
static uint64_t hset[1<<16]; static long nuniq=0;
static int add_unique(const uint32_t*M){ uint64_t h=1469598103934665603ull; for(int j=0;j<16;j++){ h^=M[j]; h*=1099511628211ull; } if(!h) h=1;
  for(uint32_t i=(uint32_t)h&0xFFFF;;i=(i+1)&0xFFFF){ if(hset[i]==h) return 0; if(!hset[i]){ if(nuniq<(1<<15)){ hset[i]=h; nuniq++; } return 1; } } }
typedef struct { uint64_t a,b; uint32_t c; } nv_t;
static int cmpv(const void*x,const void*y){ const nv_t*p=x,*q=y; if(p->a!=q->a) return p->a<q->a?-1:1; if(p->b!=q->b) return p->b<q->b?-1:1; return 0; }
static int cmpc(const void*x,const void*y){ uint32_t a=((const nv_t*)x)->c, b=((const nv_t*)y)->c; return a>b?-1:a<b; }
static uint64_t modinv(uint64_t a,uint64_t m){ int64_t t=0,nt=1; int64_t r=(int64_t)m,nr=(int64_t)(a%m); while(nr){ int64_t q=r/nr,tmp; tmp=t-q*nt; t=nt; nt=tmp; tmp=r-q*nr; r=nr; nr=tmp; } if(r!=1) return 0; if(t<0) t+=(int64_t)m; return (uint64_t)t; }
static void fwdcheck(const st_t*s,uint32_t*M,int*ok){ for(int j=0;j<16;j++) M[j]=Wt(s,j);
  uint32_t a=IVA,b=IVB,c=IVC,d=IVD; for(int t=0;t<31;t++){ uint32_t f,g; if(t<16){ f=F(b,c,d); g=t; } else { f=G(b,c,d); g=(5*t+1)%16; }
    uint32_t tmp=d; d=c; c=b; b=b+rotl(a+f+K[t]+M[g],S[t]); a=tmp; }
  *ok=(a==TA && b==TB && c==TC && d==TD); }
/* per variant: inverse mod N5, direction of f2, mod-5 solution lists, noise table (x_nu mod N5, nu mod 5) */
typedef struct { uint32_t x9,x10; } tv_t;
static uint64_t ID[2][2][2], U1[2],U2[2], Wd9[2],Wd10[2]; static int ns5[2][25]; static uint8_t s5[2][25][25][2];
static tv_t*tabc[2]; static int coff[2][26]; static int ncons[2][25]; static uint8_t cons[2][25][25], rmap[25][25];
int main(int argc,char**argv){
  if(argc<7){ fprintf(stderr,"usage: z31 A B C D seed seconds [tablesize] [samples] [kmax]\n"); return 2; }
  TA=strtoul(argv[1],0,16); TB=strtoul(argv[2],0,16); TC=strtoul(argv[3],0,16); TD=strtoul(argv[4],0,16);
  sm_s=strtoull(argv[5],0,10); double secs=atof(argv[6]); int TS=argc>7?atoi(argv[7]):512; long NS=argc>8?atol(argv[8]):(1L<<20);
  int KMAX=argc>9?atoi(argv[9]):5;
  P2[0]=1; for(int k=1;k<=32;k++) P2[k]=(P2[k-1]*2)%NN;
  for(int a=0;a<25;a++) for(int b=0;b<25;b++) rmap[a][b]=(uint8_t)(((a/5+b/5)%5)*5+((a%5+b%5)%5));
  struct timespec t0,t1; clock_gettime(CLOCK_MONOTONIC,&t0);
  st_t s;
  for(int var=0;var<2;var++){
    nv_t*sam=malloc(sizeof(nv_t)*NS); uint64_t A1=0,B1=0,A2=0,B2=0;
    for(long i=0;i<NS;i++){ next_outer(); s=base; uint32_t q9=(uint32_t)sm(), q10=(uint32_t)sm(); uint32_t f2=F(q9,Q(&s,8),Q(&s,7));
      st_t s2=s; block(&s2,q9,q10); uint32_t t1v,t2v; trueabs(&s2,var,&t1v,&t2v); uint64_t i1,i2; ideal(&s,var,q9%NN,q10%NN,f2%NN,&i1,&i2);
      sam[i].a=md((int64_t)(t1v%NN)-(int64_t)i1); sam[i].b=md((int64_t)(t2v%NN)-(int64_t)i2); sam[i].c=1;
      if(i==0){ uint64_t c1,c2,x1,x2,y1,y2,f1,fz; ideal(&s,var,0,0,0,&c1,&c2); ideal(&s,var,1,0,0,&x1,&x2); ideal(&s,var,0,1,0,&y1,&y2);
        A1=md((int64_t)x1-(int64_t)c1); A2=md((int64_t)x2-(int64_t)c2); B1=md((int64_t)y1-(int64_t)c1); B2=md((int64_t)y2-(int64_t)c2);
        ideal(&s,var,0,0,1,&f1,&fz); U1[var]=md((int64_t)f1-(int64_t)c1); U2[var]=md((int64_t)fz-(int64_t)c2); } }
    qsort(sam,NS,sizeof(nv_t),cmpv); long nd=0; for(long i=0;i<NS;i++){ if(nd>0 && sam[nd-1].a==sam[i].a && sam[nd-1].b==sam[i].b) sam[nd-1].c++; else sam[nd++]=sam[i]; }
    qsort(sam,nd,sizeof(nv_t),cmpc); int tsv= TS<nd? TS:(int)nd; long cov=0; for(int i=0;i<tsv;i++) cov+=sam[i].c;
    uint64_t det=md((int64_t)mulN(A1,B2,NN)-(int64_t)mulN(A2,B1,NN)); uint64_t di=modinv(det%N5,N5);
    ID[var][0][0]=mulN(B2%N5,di,N5); ID[var][0][1]=mulN((N5-B1%N5)%N5,di,N5); ID[var][1][0]=mulN((N5-A2%N5)%N5,di,N5); ID[var][1][1]=mulN(A1%N5,di,N5);
    uint64_t u1=U1[var]%N5, u2=U2[var]%N5;   /* x(g) = ID*(-c0) - f2*ID*U */
    Wd9[var]=(mulN(ID[var][0][0],u1,N5)+mulN(ID[var][0][1],u2,N5))%N5; Wd10[var]=(mulN(ID[var][1][0],u1,N5)+mulN(ID[var][1][1],u2,N5))%N5;
    memset(ns5[var],0,sizeof ns5[var]);   /* mod-5 solution lists of [A1 B1; A2 B2](a,b) = r */
    for(int a=0;a<5;a++) for(int b=0;b<5;b++){ int r1=(int)((A1%5*a+B1%5*b)%5), r2=(int)((A2%5*a+B2%5*b)%5); int r=r1*5+r2;
      s5[var][r][ns5[var][r]][0]=(uint8_t)a; s5[var][r][ns5[var][r]][1]=(uint8_t)b; ns5[var][r]++; }
    /* table entries: x = ID*(-nu) mod N5, class = (-nu) mod 5; counting sort by class */
    tv_t*tmp=malloc(sizeof(tv_t)*tsv); uint8_t*cl=malloc(tsv); int cnt[25]={0};
    for(int i=0;i<tsv;i++){ uint64_t r1=md(-(int64_t)sam[i].a), r2=md(-(int64_t)sam[i].b);
      tmp[i].x9=(uint32_t)((mulN(ID[var][0][0],r1%N5,N5)+mulN(ID[var][0][1],r2%N5,N5))%N5);
      tmp[i].x10=(uint32_t)((mulN(ID[var][1][0],r1%N5,N5)+mulN(ID[var][1][1],r2%N5,N5))%N5);
      cl[i]=(uint8_t)((r1%5)*5+(r2%5)); cnt[cl[i]]++; }
    coff[var][0]=0; for(int c=0;c<25;c++) coff[var][c+1]=coff[var][c]+cnt[c];
    tabc[var]=malloc(sizeof(tv_t)*(tsv+1)); int pos[25]; for(int c=0;c<25;c++) pos[c]=coff[var][c];
    for(int i=0;i<tsv;i++) tabc[var][pos[cl[i]]++]=tmp[i];
    free(tmp); free(cl);
    for(int rg=0;rg<25;rg++){ ncons[var][rg]=0; for(int tr=0;tr<25;tr++) if(ns5[var][rmap[rg][tr]]) cons[var][rg][ncons[var][rg]++]=(uint8_t)tr; }
    int mx=0; for(int r=0;r<25;r++) if(ns5[var][r]>mx) mx=ns5[var][r];
    printf("# var %d: distinct=%ld top%d covers %.3f det=%08llx gcd5 inv_mod_N5=%s mod5 max solutions=%d consistent classes=%d/25\n",
           var,nd,tsv,(double)cov/NS,(unsigned long long)det,di?"ok":"FAIL",mx,ncons[var][0]);
    free(sam); }
  clock_gettime(CLOCK_MONOTONIC,&t1); printf("# tables built in %.2fs, KMAX=%d\n",(t1.tv_sec-t0.tv_sec)+1e-9*(t1.tv_nsec-t0.tv_nsec),KMAX); fflush(stdout);
  long outers=0,inst=0,guesses=0,cands=0,absol=0,sols=0,ver=0; int printed=0;
  for(;;){ clock_gettime(CLOCK_MONOTONIC,&t1); double el=(t1.tv_sec-t0.tv_sec)+1e-9*(t1.tv_nsec-t0.tv_nsec); if(el>secs) break;
    for(int rep=0;rep<64;rep++){
      uint32_t Dm; do { Dm=next_outer(); outers++; } while(__builtin_popcount(Dm)>KMAX);
      s=base; inst++; uint32_t Q7=Q(&s,7);
      for(int var=0;var<2;var++){ uint64_t c1,c2; ideal(&s,var,0,0,0,&c1,&c2);
        uint64_t r1=md(-(int64_t)c1), r2=md(-(int64_t)c2);
        uint64_t x09=(mulN(ID[var][0][0],r1%N5,N5)+mulN(ID[var][0][1],r2%N5,N5))%N5, x010=(mulN(ID[var][1][0],r1%N5,N5)+mulN(ID[var][1][1],r2%N5,N5))%N5;
        uint32_t g=0;
        for(;;){ guesses++;
          uint64_t f2=(uint64_t)(Q7^g)%NN;
          uint32_t xg9=(uint32_t)((x09+N5-mulN(f2%N5,Wd9[var],N5))%N5), xg10=(uint32_t)((x010+N5-mulN(f2%N5,Wd10[var],N5))%N5);
          int rg=(int)((r1+5*NN-(f2*U1[var])%5)%5)*5+(int)((r2+5*NN-(f2*U2[var])%5)%5);   /* (-c(g)) mod 5 */
          for(int c=0;c<ncons[var][rg];c++){ int tr=cons[var][rg][c], r=rmap[rg][tr];
            const tv_t*T=tabc[var]+coff[var][tr]; int cntc=coff[var][tr+1]-coff[var][tr];
            for(int i=0;i<cntc;i++){
              uint32_t x9=xg9+T[i].x9; if(x9>=(uint32_t)N5) x9-=(uint32_t)N5;
              for(int j=0;j<5;j++){ uint32_t q9=x9+(uint32_t)j*(uint32_t)N5; if((q9&Dm)!=g) continue;
                int s9=(int)(q9%5); uint32_t x10=xg10+T[i].x10; if(x10>=(uint32_t)N5) x10-=(uint32_t)N5; int m10=(int)(x10%5);
                for(int k=0;k<ns5[var][r];k++){ if(s5[var][r][k][0]!=s9) continue;
                  int j10=((s5[var][r][k][1]+5-m10)*4)%5; uint32_t q10=x10+(uint32_t)j10*(uint32_t)N5;
                  cands++; if(!check_abs(&s,var,q9,q10)) continue; absol++;
                  if(F(q10,q9,Q(&s,8))!=(var? q9 : Q(&s,8))) continue;   /* TRUE C18 with the real mux */
                  st_t s2=s; block(&s2,q9,q10);
                  if(Wt(&s2,18)!=Wt(&s2,11) || Wt(&s2,21)!=Wt(&s2,10) || Wt(&s2,25)!=Wt(&s2,14)) { printf("BUG check mismatch\n"); continue; }
                  sols++; uint32_t M[16]; int ok; fwdcheck(&s2,M,&ok); if(ok) ver++;
                  int uq= ok? add_unique(M) : 1;
                  if(uq && printed<100){ printed++; clock_gettime(CLOCK_MONOTONIC,&t1);
                    printf("%s t=%.3fs inst=%ld var=%d wtD=%d Q0=%08x Q9=%08x Q10=%08x block=",ok?"HIT":"BAD",(t1.tv_sec-t0.tv_sec)+1e-9*(t1.tv_nsec-t0.tv_nsec),inst,var,__builtin_popcount(Dm),Q(&s2,0),q9,q10);
                    for(int jj=0;jj<16;jj++){ for(int b=0;b<4;b++) printf("%02x",(M[jj]>>(8*b))&0xff); } printf("\n"); fflush(stdout); }
                  if(ok && getenv("FIRST")){ clock_gettime(CLOCK_MONOTONIC,&t1); printf("# first verified preimage after %.3fs instances=%ld outers=%ld\n",(t1.tv_sec-t0.tv_sec)+1e-9*(t1.tv_nsec-t0.tv_nsec),inst,outers); return 0; } } } } }
          if(g==Dm) break;
          g=(g-Dm)&Dm; } } } }
  clock_gettime(CLOCK_MONOTONIC,&t1); double el=(t1.tv_sec-t0.tv_sec)+1e-9*(t1.tv_nsec-t0.tv_nsec);
  printf("# done %.2fs outers=%ld families=%ld instances=%ld guesses=%ld candidates=%ld absorbed_solutions=%ld true_solutions=%ld verified=%ld unique=%ld (%.3f unique/s, %.0f absorbed/s)\n",
         el,outers,fams,inst,guesses,cands,absol,sols,ver,nuniq,nuniq/el,absol/el);
  return 0; }
