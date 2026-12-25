// Contagens e trocas da decomposição em três fatores: O = ordem dos dias dentro do mês, A = distribuição do calor entre os anos,
// F = distribuição mensal de temperatura do período. É compilado por nucleo.py na primeira execução.
#include <vector>
#include <algorithm>
#include <cstring>
#include <cstdint>
#include <cmath>
#include <omp.h>
using namespace std;
typedef float f32;
static const int NL=4; static int LL[NL]={5,7,10,14};
extern "C" {
void set_L(const int*l){for(int i=0;i<NL;i++)LL[i]=l[i];}
// para cada município: valores ordenados por mês civil (SV), posto do dia dentro do mês de cada ano (W) e postos do período ordenados dentro desse mês (SR)
void prep(const f32*X,int nm,int nd,const int*S0,const int*sm,int ns,const int*off /*13*/,f32*SV,int16_t*SR,uint8_t*W){
 #pragma omp parallel
 { vector<pair<f32,int>> v; vector<int> rk(nd);
 #pragma omp for schedule(dynamic,32)
 for(int m=0;m<nm;m++){ const f32*x=X+(size_t)m*nd; f32*sv=SV+(size_t)m*nd; int16_t*sr=SR+(size_t)m*nd; uint8_t*w=W+(size_t)m*nd;
  for(int k=0;k<12;k++){ v.clear(); for(int s=0;s<ns;s++) if(sm[s]==k) for(int t=S0[s];t<S0[s+1];t++) v.push_back({x[t],t}); sort(v.begin(),v.end()); for(size_t i=0;i<v.size();i++){ sv[off[k]+i]=v[i].first; rk[v[i].second]=i; } }
  for(int s=0;s<ns;s++){ int a=S0[s],n=S0[s+1]-a; int o[31]; for(int i=0;i<n;i++)o[i]=i; sort(o,o+n,[&](int p,int q){return rk[a+p]<rk[a+q];}); for(int i=0;i<n;i++){ sr[a+i]=rk[a+o[i]]; w[a+o[i]]=i; } } } } }
// sorteio de anos: ys[j] = ano de origem do ano j da réplica; todos os meses civis têm o mesmo tamanho
void reamostra(const f32*SV,const int16_t*SR,const uint8_t*W,int nm,int nd,const int*S0,const int*sm,int ns,const int*off,const int*ys,int ny,f32*SVn,int16_t*SRn,uint8_t*Wn){
 #pragma omp parallel
 { vector<int> yo(1000),cnt(ny); vector<vector<int>> lst(ny); for(int j=0;j<ny;j++) lst[ys[j]].push_back(j);
 #pragma omp for schedule(static)
 for(int m=0;m<nm;m++){ size_t q=(size_t)m*nd; for(int k=0;k<12;k++){ int N=off[k+1]-off[k]; for(int y=0;y<ny;y++){ int s=y*12+k; for(int t=S0[s];t<S0[s+1];t++) yo[SR[q+t]]=y; cnt[y]=0; }
   int r=0; for(int i=0;i<N;i++) for(int j:lst[yo[i]]){ SVn[q+off[k]+r]=SV[q+off[k]+i]; SRn[q+S0[j*12+k]+cnt[j]++]=r; r++; }
   for(int j=0;j<ny;j++){ int a=S0[j*12+k],b=S0[ys[j]*12+k]; memcpy(Wn+q+a,W+q+b,S0[j*12+k+1]-a); } } } } }
// série contrafactual: meses e postos de a, ordem dentro do mês omap[s] de o, valores de f
void compoe(const f32*SVf,const int*offf,int ndf,const int16_t*SRa,const int*S0a,const int*sma,int nsa,const int*offa,int nda,const uint8_t*Wo,const int*S0o,int ndo,const int*omap,int nm,f32*Y){
 #pragma omp parallel for schedule(static)
 for(int m=0;m<nm;m++) for(int s=0;s<nsa;s++){ int k=sma[s],Na=offa[k+1]-offa[k],Nf=offf[k+1]-offf[k],a=S0a[s],n=S0a[s+1]-a,b=S0o[omap[s]]; const f32*sv=SVf+(size_t)m*ndf+offf[k]; const int16_t*sr=SRa+(size_t)m*nda+a; const uint8_t*w=Wo+(size_t)m*ndo+b; f32*y=Y+(size_t)m*nda+a;
  for(int i=0;i<n;i++){ int r=sr[w[i]]; if(Na==Nf) y[i]=sv[r]; else { double p=(r+.5)/Na*Nf-.5; if(p<0)p=0; if(p>Nf-1)p=Nf-1; int j=(int)p; if(j>Nf-2)j=Nf-2; double g=p-j; y[i]=sv[j]*(1-g)+sv[j+1]*g; } } } }
void embaralha(const f32*X,int nm,int nd,const int*S0,int ns,uint64_t sem,f32*Y){
 #pragma omp parallel for schedule(static)
 for(int m=0;m<nm;m++){ uint64_t z=sem*0x9E3779B97F4A7C15ULL+(uint64_t)m*0xD1B54A32D192ED03ULL+1; auto rnd=[&](){ z^=z<<13; z^=z>>7; z^=z<<17; return z; }; for(int i=0;i<4;i++)rnd(); f32*y=Y+(size_t)m*nd; memcpy(y,X+(size_t)m*nd,nd*sizeof(f32)); for(int s=0;s<ns;s++) for(int t=S0[s+1]-1;t>S0[s];t--){ int j=S0[s]+(int)((rnd()>>11)%(uint64_t)(t-S0[s]+1)); swap(y[t],y[j]); } } }
// saída por município x ano: 0 total, 1 maior sequência, 2 a 5 noites em sequências de L ou mais; esp: valor esperado das quatro últimas com os dias de cada mês embaralhados
void mede(const f32*X,int nd,const int*src,int nm,const long*cst,const f32*TH /*cel x 12*/,const double*wp,const int*S0,const int*sm,const int*sy,int ns,int ny,int esp,double*out,double*oe){
 // p(a;h,n): chance de uma janela com a dias de um mês de n dias e h noites quentes ser toda quente
 static double T[2*NL][4][32][32][4]; int LW[2*NL]; for(int i=0;i<NL;i++){LW[2*i]=LL[i];LW[2*i+1]=LL[i]+1;}
 if(esp){ auto p=[](int a,int h,int n){ if(a>h)return 0.0; double r=1; for(int i=0;i<a;i++) r*=double(h-i)/double(n-i); return r; };
  memset(T,0,sizeof T);
  for(int l=0;l<2*NL;l++){int L=LW[l]; for(int n1=28;n1<=31;n1++)for(int h1=0;h1<=n1;h1++)for(int n2=28;n2<=31;n2++)for(int h2=0;h2<=n2;h2++){ double q=0; for(int a=1;a<L;a++) q+=p(a,h1,n1)*p(L-a,h2,n2); T[l][n1-28][h1][h2][n2-28]=q+(n1-L+1)*p(L,h1,n1); } } }
 #pragma omp parallel
 { vector<int> r,cw,tot,mx,hc; vector<uint8_t> H;
 #pragma omp for schedule(dynamic,16)
 for(int m=0;m<nm;m++){ long c0=cst[m]; int K=cst[m+1]-c0; if(!K)continue; const f32*x=X+(size_t)src[m]*nd; r.assign(K,0); cw.assign(2*NL*K,0); tot.assign(K,0); mx.assign(K,0); hc.assign(K,0); if(esp)H.assign((size_t)ns*K,0); vector<f32> th(K); int zero=1;
  double*o=out+(size_t)m*ny*6; double*e=oe?oe+(size_t)m*ny*NL:nullptr; for(int i=0;i<ny*6;i++)o[i]=0; if(esp)for(int i=0;i<ny*NL;i++)e[i]=0; const double*w=wp+c0;
  for(int s=0;s<ns;s++){ int k=sm[s]; f32 tmin=1e9; for(int c=0;c<K;c++){ th[c]=TH[(c0+c)*12+k]; tmin=min(tmin,th[c]); hc[c]=0; }
   for(int t=S0[s];t<S0[s+1];t++){ f32 v=x[t]; if(v<tmin){ if(!zero){ for(int c=0;c<K;c++)r[c]=0; zero=1;} continue; } zero=0; int*R=r.data(),*Hc=hc.data(),*Mx=mx.data(); const f32*Th=th.data();
     #pragma omp simd
     for(int c=0;c<K;c++){ int q=v>=Th[c]; R[c]=(R[c]+1)*q; Hc[c]+=q; Mx[c]=R[c]>Mx[c]?R[c]:Mx[c]; }
     for(int l=0;l<2*NL;l++){ int L=LW[l]; int*Q=cw.data()+l*K;
      #pragma omp simd
      for(int c=0;c<K;c++) Q[c]+=R[c]>=L; } }
   for(int c=0;c<K;c++){ tot[c]+=hc[c]; if(esp)H[(size_t)s*K+c]=hc[c]; }
   if(s==ns-1||sy[s+1]!=sy[s]){ int y=sy[s]; double a0=0,a1=0; for(int c=0;c<K;c++){ a0+=w[c]*tot[c]; a1+=w[c]*min(mx[c],365); tot[c]=0; mx[c]=0; } o[y*6]=a0;o[y*6+1]=a1; for(int i=0;i<NL;i++){ double u=0; int*A=cw.data()+2*i*K,*B=A+K; for(int c=0;c<K;c++){ u+=w[c]*(double(LL[i])*A[c]-double(LL[i]-1)*B[c]); A[c]=B[c]=0; } o[y*6+2+i]=u; } } }
  if(esp) for(int s=0;s<ns;s++){ int n1=S0[s+1]-S0[s],y=sy[s]; int n2=s<ns-1?S0[s+2]-S0[s+1]:28; const uint8_t*h1=H.data()+(size_t)s*K,*h2=s<ns-1?h1+K:nullptr; for(int c=0;c<K;c++){ int a=h1[c],b=h2?h2[c]:0; if(!a)continue; for(int i=0;i<NL;i++) e[y*NL+i]+=w[c]*(LL[i]*T[2*i][n1-28][a][b][n2-28]-(LL[i]-1)*T[2*i+1][n1-28][a][b][n2-28]); } } } } }
}
