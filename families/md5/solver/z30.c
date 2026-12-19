// z30.c (v2: exact check instead of mod-N consistency per lift; v1 kept as z30_v1.c) — zero-residual N30 construction with absorption + direct 2x2 carry-noise solver (Discovery, 2026-09-25).
// Task: MD5 compression, steps 0..29, standard IV, raw block, state before feed-forward = target (A,B,C,D).
// Design (padm8 ZEROCHK, s5/n30_zero_cfg.txt): Q5=0 Q6=0 Q7=Q8 Q12=0 Q13=~0 Q15=0 Q16=0 Q21=Q22=Q23=~0 Q25=Q26(=A).
// Q0 free -> Q1,Q2,Q3,Q17,Q4(const),Q19,Q18,Q20 explicit; 6-block in (Q24,Q10): Q9,Q8,Q14,Q11 explicit, left C24 and C18.
// C18 holds F(Q10,Q9,Q8): absorbed as Q8 (variant 0) or Q9 (variant 1) to get a linear 2x2 system mod N = 2^32-1; the most
// frequent joint carry-noise pairs (planted sampling at start) give candidates (lift mod N/3 -> 9 candidates, det gcd 3);
// every candidate is recomputed exactly and must satisfy the TRUE C24 and C18; every solution is run forward 30 steps.
// Usage: z30 A B C D seed seconds [tablesize] [samples]   (env FIRST=1: stop at the first verified preimage)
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
static const uint32_t K[30]={0xD76AA478,0xE8C7B756,0x242070DB,0xC1BDCEEE,0xF57C0FAF,0x4787C62A,0xA8304613,0xFD469501,
 0x698098D8,0x8B44F7AF,0xFFFF5BB1,0x895CD7BE,0x6B901122,0xFD987193,0xA679438E,0x49B40821,0xF61E2562,0xC040B340,
 0x265E5A51,0xE9B6C7AA,0xD62F105D,0x02441453,0xD8A1E681,0xE7D3FBC8,0x21E1CDE6,0xC33707D6,0xF4D50D87,0x455A14ED,0xA9E3E905,0xFCEFA3F8};
static const int S[30]={7,12,17,22,7,12,17,22,7,12,17,22,7,12,17,22,5,9,14,20,5,9,14,20,5,9,14,20,5,9};
static const uint32_t IVA=0x67452301u, IVB=0xEFCDAB89u, IVC=0x98BADCFEu, IVD=0x10325476u;
static const uint64_t NN=0xFFFFFFFFull, N3=0x55555555ull;
static uint64_t P2[33];
static inline uint64_t md(int64_t a){ int64_t r=a%(int64_t)NN; if(r<0) r+=NN; return (uint64_t)r; }
static inline uint64_t mulN(uint64_t a,uint64_t b,uint64_t m){ return (uint64_t)(((unsigned __int128)a*b)%m); }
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
static void outer(st_t*s,uint32_t q0){ memset(s,0,sizeof *s);
  Q(s,-4)=IVA; Q(s,-1)=IVB; Q(s,-2)=IVC; Q(s,-3)=IVD; Q(s,26)=TA; Q(s,27)=TD; Q(s,28)=TC; Q(s,29)=TB;
  Q(s,5)=0; Q(s,6)=0; Q(s,12)=0; Q(s,13)=~0u; Q(s,15)=0; Q(s,16)=0; Q(s,21)=~0u; Q(s,22)=~0u; Q(s,23)=~0u; Q(s,25)=TA;
  Q(s,0)=q0;
  Q(s,1)=fw(s,1,0u-K[16]);
  Q(s,2)=fw(s,2,rotr(TB-TC,S[29])-TA-G(TC,TD,TA)-K[29]);
  Q(s,3)=fw(s,3,1u-TA-K[26]);
  Q(s,17)=rotl(0u-Q(s,2)-Q(s,3)-K[6]-1u+K[17],S[17]);
  Q(s,4)=0u-K[8]-rotr(TD-TA,S[27])-1u+TA+K[27];
  uint32_t w4=rotr(Q(s,4)-Q(s,3),S[4])-Q(s,0)-F(Q(s,3),Q(s,2),Q(s,1))-K[4];
  Q(s,19)=1u-K[23]-w4;
  uint32_t w0=rotr(Q(s,0)-Q(s,-1),S[0])-Q(s,-4)-F(Q(s,-1),Q(s,-2),Q(s,-3))-K[0];
  Q(s,18)=Q(s,19)-rotl(w0+Q(s,17)+K[19],S[19]);
  uint32_t w5=rotr(0u-Q(s,4),S[5])-Q(s,1)-F(Q(s,4),Q(s,3),Q(s,2))-K[5];
  Q(s,20)=Q(s,19)+rotl(w5+G(Q(s,19),Q(s,18),Q(s,17))+K[20],S[20]); }
static inline void block(st_t*s,uint32_t q24,uint32_t q10){
  Q(s,24)=q24; Q(s,10)=q10;
  uint32_t w28=rotr(TC-TD,S[28])-q24-(TD&TA)-K[28];
  Q(s,9)=~0u-K[13]-w28-q10;
  uint32_t w21=rotr(~Q(s,20),S[21])-Q(s,17)-G(Q(s,20),Q(s,19),Q(s,18))-K[21];
  Q(s,8)=rotr(q10-Q(s,9),S[10])-K[10]-w21; Q(s,7)=Q(s,8);
  uint32_t w25=rotr(TA-q24,S[25])+1u-q24-K[25];
  Q(s,14)=rotl(w25+q10+K[14],S[14])-1u;
  uint32_t w22=0u-Q(s,18)-(Q(s,19)|Q(s,20))-K[22];
  Q(s,11)=rotr(0u-Q(s,14),S[15])-Q(s,14)-K[15]-w22; }
static inline void trueabs(const st_t*s,int var,uint32_t*e1,uint32_t*e2){   /* residuals with absorbed mux */
  *e1=Wt(s,24)-Wt(s,9);
  uint32_t fabs= var? Q(s,9) : Q(s,8);
  uint32_t m11=rotr(Q(s,11)-Q(s,10),S[11])-Q(s,8)-fabs-K[11];
  *e2=Wt(s,18)-m11; }
static inline void ideal(const st_t*s,int var,uint64_t q24,uint64_t q10,uint64_t*e1,uint64_t*e2){
  int64_t w28=(int64_t)rrN((int64_t)TC-TD,S[28])-(int64_t)q24-(int64_t)(TD&TA)-(int64_t)K[28];
  int64_t q9=md(-1-(int64_t)K[13]-w28-(int64_t)q10);
  int64_t w21=(int64_t)rrN(-(int64_t)Q(s,20),S[21])-(int64_t)Q(s,17)-(int64_t)G(Q(s,20),Q(s,19),Q(s,18))-(int64_t)K[21];
  int64_t q8=md((int64_t)rrN((int64_t)q10-q9,S[10])-(int64_t)K[10]-w21);
  int64_t w25=(int64_t)rrN((int64_t)TA-(int64_t)q24,S[25])+1-(int64_t)q24-(int64_t)K[25];
  int64_t q14=md((int64_t)rlN(w25+(int64_t)q10+(int64_t)K[14],S[14])-1);
  int64_t w22=-(int64_t)Q(s,18)-(int64_t)(Q(s,19)|Q(s,20))-(int64_t)K[22];
  int64_t q11=md((int64_t)rrN(-q14,S[15])-q14-(int64_t)K[15]-w22);
  *e1=md((int64_t)rrN((int64_t)q24+1,S[24])-(int64_t)Q(s,20)+1-(int64_t)K[24]-((int64_t)rrN(q9-q8,S[9])-q8-(int64_t)K[9]));
  int64_t fabs= var? q9 : q8;
  *e2=md((int64_t)rrN((int64_t)Q(s,18)-(int64_t)Q(s,17),S[18])-q14-(int64_t)K[18]-((int64_t)rrN(q11-(int64_t)q10,S[11])-q8-fabs-(int64_t)K[11])); }
typedef struct { uint64_t a,b; uint32_t c; } nv_t;
static int cmpv(const void*x,const void*y){ const nv_t*p=x,*q=y; if(p->a!=q->a) return p->a<q->a?-1:1; if(p->b!=q->b) return p->b<q->b?-1:1; return 0; }
static int cmpc(const void*x,const void*y){ uint32_t a=((const nv_t*)x)->c, b=((const nv_t*)y)->c; return a>b?-1:a<b; }
static uint64_t modinv(uint64_t a,uint64_t m){ int64_t t=0,nt=1; int64_t r=(int64_t)m,nr=(int64_t)(a%m); while(nr){ int64_t q=r/nr,tmp; tmp=t-q*nt; t=nt; nt=tmp; tmp=r-q*nr; r=nr; nr=tmp; } if(r!=1) return 0; if(t<0) t+=(int64_t)m; return (uint64_t)t; }
static void fwdcheck(const st_t*s,uint32_t*M,int*ok){ for(int j=0;j<16;j++) M[j]=Wt(s,j);
  uint32_t a=IVA,b=IVB,c=IVC,d=IVD; for(int t=0;t<30;t++){ uint32_t f,g; if(t<16){ f=F(b,c,d); g=t; } else { f=G(b,c,d); g=(5*t+1)%16; }
    uint32_t tmp=d; d=c; c=b; b=b+rotl(a+f+K[t]+M[g],S[t]); a=tmp; }
  *ok=(a==TA && b==TB && c==TC && d==TD); }
int main(int argc,char**argv){
  if(argc<7){ fprintf(stderr,"usage: z30 A B C D seed seconds [tablesize] [samples]\n"); return 2; }
  TA=strtoul(argv[1],0,16); TB=strtoul(argv[2],0,16); TC=strtoul(argv[3],0,16); TD=strtoul(argv[4],0,16);
  sm_s=strtoull(argv[5],0,10); double secs=atof(argv[6]); int TS=argc>7?atoi(argv[7]):1024; long NS=argc>8?atol(argv[8]):(1L<<17);
  P2[0]=1; for(int k=1;k<=32;k++) P2[k]=(P2[k-1]*2)%NN;
  struct timespec t0,t1; clock_gettime(CLOCK_MONOTONIC,&t0);
  st_t s; nv_t*tab[2]; int ts[2]; uint64_t A1[2],B1[2],A2[2],B2[2],ID[2][2][2];
  for(int var=0;var<2;var++){
    nv_t*sam=malloc(sizeof(nv_t)*NS);
    for(long i=0;i<NS;i++){ outer(&s,(uint32_t)sm()); uint32_t q24=(uint32_t)sm(), q10=(uint32_t)sm(); block(&s,q24,q10);
      uint32_t t1,t2; trueabs(&s,var,&t1,&t2); uint64_t i1,i2; ideal(&s,var,q24%NN,q10%NN,&i1,&i2);
      sam[i].a=md((int64_t)(t1%NN)-(int64_t)i1); sam[i].b=md((int64_t)(t2%NN)-(int64_t)i2); sam[i].c=1;
      if(i==0){ uint64_t c1,c2,x1,x2,y1,y2; ideal(&s,var,0,0,&c1,&c2); ideal(&s,var,1,0,&x1,&x2); ideal(&s,var,0,1,&y1,&y2);
        A1[var]=md((int64_t)x1-(int64_t)c1); A2[var]=md((int64_t)x2-(int64_t)c2); B1[var]=md((int64_t)y1-(int64_t)c1); B2[var]=md((int64_t)y2-(int64_t)c2); } }
    qsort(sam,NS,sizeof(nv_t),cmpv); long nd=0; for(long i=0;i<NS;i++){ if(nd>0 && sam[nd-1].a==sam[i].a && sam[nd-1].b==sam[i].b) sam[nd-1].c++; else sam[nd++]=sam[i]; }
    qsort(sam,nd,sizeof(nv_t),cmpc); ts[var]= TS<nd? TS:(int)nd; long cov=0; for(int i=0;i<ts[var];i++) cov+=sam[i].c; tab[var]=sam;
    uint64_t det=md((int64_t)mulN(A1[var],B2[var],NN)-(int64_t)mulN(A2[var],B1[var],NN)); uint64_t di=modinv(det%N3,N3);
    /* inverse matrix mod N3: [B2 -B1; -A2 A1]/det */
    ID[var][0][0]=mulN(B2[var]%N3,di,N3); ID[var][0][1]=mulN((N3-B1[var]%N3)%N3,di,N3); ID[var][1][0]=mulN((N3-A2[var]%N3)%N3,di,N3); ID[var][1][1]=mulN(A1[var]%N3,di,N3);
    printf("# var %d: distinct=%ld top%d covers %.3f det=%08llx inv_mod_N3=%s\n",var,nd,ts[var],(double)cov/NS,(unsigned long long)det,di?"ok":"FAIL"); }
  clock_gettime(CLOCK_MONOTONIC,&t1); printf("# tables built in %.2fs\n",(t1.tv_sec-t0.tv_sec)+1e-9*(t1.tv_nsec-t0.tv_nsec)); fflush(stdout);
  long inst=0,cands=0,absol=0,sols=0,ver=0; int printed=0;
  for(;;){ clock_gettime(CLOCK_MONOTONIC,&t1); double el=(t1.tv_sec-t0.tv_sec)+1e-9*(t1.tv_nsec-t0.tv_nsec); if(el>secs) break;
    for(int rep=0;rep<256;rep++){ outer(&s,(uint32_t)sm()); inst++;
      for(int var=0;var<2;var++){ uint64_t c1,c2; ideal(&s,var,0,0,&c1,&c2);
        for(int i=0;i<ts[var];i++){
          uint64_t r1=md(-(int64_t)tab[var][i].a-(int64_t)c1), r2=md(-(int64_t)tab[var][i].b-(int64_t)c2);
          uint64_t x=(mulN(ID[var][0][0],r1%N3,N3)+mulN(ID[var][0][1],r2%N3,N3))%N3;   /* q24 mod N3 */
          uint64_t y=(mulN(ID[var][1][0],r1%N3,N3)+mulN(ID[var][1][1],r2%N3,N3))%N3;   /* q10 mod N3 */
          for(int kx=0;kx<3;kx++) for(int ky=0;ky<3;ky++){ uint64_t q24=x+kx*N3, q10=y+ky*N3; if(q24>=NN||q10>=NN) continue;
            /* v2: no mod-N consistency pass; the exact check below is cheaper */
            cands++; st_t s2=s; block(&s2,(uint32_t)q24,(uint32_t)q10); uint32_t t1v,t2v; trueabs(&s2,var,&t1v,&t2v); if(t1v||t2v) continue; absol++;
            if(Wt(&s2,18)!=Wt(&s2,11)) continue;   /* TRUE C18 with the real mux */
            sols++; uint32_t M[16]; int ok; fwdcheck(&s2,M,&ok); if(ok) ver++;
            if(printed<5){ printed++; clock_gettime(CLOCK_MONOTONIC,&t1);
              printf("%s t=%.3fs inst=%ld var=%d Q0=%08x Q24=%08x Q10=%08x block=",ok?"HIT":"BAD",(t1.tv_sec-t0.tv_sec)+1e-9*(t1.tv_nsec-t0.tv_nsec),inst,var,Q(&s2,0),(uint32_t)q24,(uint32_t)q10);
              for(int j=0;j<16;j++) for(int b=0;b<4;b++) printf("%02x",(M[j]>>(8*b))&0xff);
              printf("\n"); fflush(stdout); }
            if(ok && getenv("FIRST")){ clock_gettime(CLOCK_MONOTONIC,&t1); printf("# first verified preimage after %.3fs instances=%ld\n",(t1.tv_sec-t0.tv_sec)+1e-9*(t1.tv_nsec-t0.tv_nsec),inst); return 0; } } } } } }
  clock_gettime(CLOCK_MONOTONIC,&t1); double el=(t1.tv_sec-t0.tv_sec)+1e-9*(t1.tv_nsec-t0.tv_nsec);
  printf("# done %.2fs instances=%ld candidates=%ld absorbed_solutions=%ld true_solutions=%ld verified=%ld (%.2f verified/s)\n",el,inst,cands,absol,sols,ver,ver/el);
  return 0; }
