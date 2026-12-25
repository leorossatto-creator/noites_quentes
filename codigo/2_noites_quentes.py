
"""Noites quentes v2.1: quantis corrigidos postos em ordem (rearranjo monotono), sem maximo acumulado; total e sequencias saem da mesma mascara diaria, com todas as celulas habitadas.
Uso: python 2_noites_quentes.py PASTA OBS N_THREADS   |   python 2_noites_quentes.py PASTA MODELO1,MODELO2 N_THREADS
Le cel_br.npz, projbr_in.npz, RB.npy e nexbr/ (minima diaria dos modelos). Grava v21_obs.npz e v21_MODELO.npz (campos descritos em comum.py)."""
import numpy as np, sys, pathlib, time, os
from numba import njit, prange, set_num_threads
from scipy.ndimage import distance_transform_edt
NQ=200; TAU=(np.arange(NQ)+.5)/NQ; MD=np.array([31,28.25,31,30,31,30,31,31,30,31,30,31]); SC=['ssp126','ssp245','ssp370','ssp585']
CEN=[2020,2025,2030,2035,2040,2045,2050]; TG=[2030,2035,2040,2045,2050]; THR=(20.,25.)
@njit(parallel=True,fastmath=False)
def interp(a,J,W,out,o):
    for m in prange(J.shape[0]):
        for t in range(a.shape[0]):
            v=0.0
            for q in range(4): v+=W[m,q]*a[t,J[m,q]]
            out[m,o+t]=v/100.
@njit(parallel=True)
def qmonth(H,F,ih,iff,TAU):      # quantis de Hazen (graus C) do mes, por municipio
    NM=H.shape[0]; n=len(ih)+len(iff); NQ=len(TAU); out=np.zeros((NM,NQ))
    for m in prange(NM):
        v=np.empty(n,np.float32)
        for t in range(len(ih)): v[t]=H[m,ih[t]]
        for t in range(len(iff)): v[len(ih)+t]=F[m,iff[t]]
        v.sort()
        for q in range(NQ):
            h=min(max(TAU[q]*n-.5,0.),n-1.); i=int(h); f=h-i; j=min(i+1,n-1); out[m,q]=v[i]*(1-f)+v[j]*f
    return out
def ordena(q,alvo): return np.sort(alvo,axis=-1)-q      # deslocamento que leva cada quantil q ao quantil corrigido de mesma posicao, com a curva corrigida posta em ordem crescente
@njit(parallel=True)
def corte(q,alvo,ci,lim):
    """Como a correcao em ordem e crescente, 'dia corrigido >= limiar' equivale a 'dia original >= corte'. q, alvo [12,mun,nos], alvo em ordem; lim [celula,12].
    O corte sai do primeiro no com alvo >= limiar (interpolado entre nos vizinhos); fora dos nos vale o deslocamento do extremo."""
    NQ=q.shape[2]; out=np.empty((len(ci),12))
    for c in prange(len(ci)):
        m=ci[c]
        for k in range(12):
            a=alvo[k,m]; x=q[k,m]; t=lim[c,k]; j=np.searchsorted(a,t,side='left')
            if j==0: out[c,k]=t-(a[0]-x[0])
            elif j==NQ: out[c,k]=t-(a[NQ-1]-x[NQ-1])
            else: out[c,k]=x[j-1]+(t-a[j-1])/(a[j]-a[j-1])*(x[j]-x[j-1])
    return out
def quant(H,F,mh,yh,mf,yf,a,b):
    return np.stack([qmonth(H,F,np.flatnonzero((mh==k)&(yh>=a)&(yh<=b)),np.flatnonzero((mf==k)&(yf>=a)&(yf<=b)),TAU) for k in range(12)])
@njit(parallel=True)
def ajusta(X,idx,mon,xn,dl):     # soma a cada dia a mudanca do seu quantil: xn e dl [12,mun,nos]; fora dos nos, a mudanca do extremo
    out=np.empty((len(idx),X.shape[1]),np.float32); NQ=xn.shape[2]
    for m in prange(len(idx)):
        x=X[idx[m]]
        for t in range(X.shape[1]):
            k=mon[t]; q=xn[k,m]; d=dl[k,m]; v=x[t]
            if v<=q[0]: out[m,t]=v+d[0]
            elif v>=q[NQ-1]: out[m,t]=v+d[NQ-1]
            else:
                j=np.searchsorted(q,v,side='right'); g=q[j]-q[j-1]; out[m,t]=v+d[j-1]+(v-q[j-1])/g*(d[j]-d[j-1])
    return out
@njit(parallel=True)
def conta(X,idx,mon,yr,ny,cst,CT,nd,MD,anual):
    """X[idx[m]] serie diaria continua, ja ajustada (graus C); yr=-1 no ano de aquecimento. Uma so mascara x>=limiar.
    Devolve por celula: noites/ano, noites/ano em sequencias de 10+, maior sequencia media, parte dos anos com 10+, parte dos anos com 1+; e, se anual, os valores de cada ano.
    Percorre a serie por mes do calendario: meses inteiros acima ou abaixo do limiar da celula sao resolvidos de uma vez."""
    nc=cst[-1]; R=np.zeros((5,nc)); na=ny if anual else 1; T_=np.zeros((nc,na),np.float32); L_=np.zeros((nc,na),np.float32); N_=np.zeros((nc,na),np.float32); D=X.shape[1]
    S0=np.empty(D+1,np.int64); ns=0
    for t in range(D):
        if t==0 or mon[t]!=mon[t-1] or yr[t]!=yr[t-1]: S0[ns]=t; ns+=1
    S0[ns]=D
    for m in prange(len(cst)-1):
        x=X[idx[m]]; mx=np.empty(ns); mn=np.empty(ns)
        for s in range(ns):
            a_=1e9; b_=-1e9
            for t in range(S0[s],S0[s+1]):
                v=x[t]
                if v!=v: a_=-1e9
                if v>b_: b_=v
                if v<a_: a_=v
            mn[s]=a_; mx[s]=b_
        tk=np.zeros(12); nk=np.zeros(12); ty=np.zeros(ny); ly=np.zeros(ny); n10=np.zeros(ny)
        for c in range(cst[m],cst[m+1]):
            tk[:]=0; nk[:]=0; ty[:]=0; ly[:]=0; n10[:]=0; r=0; alg=False
            for s in range(ns):
                k=mon[S0[s]]; lim=CT[c,k]-1e-6
                if not (mx[s]>=lim): r=0; continue
                a=S0[s]; b=S0[s+1]; y=yr[a]; alg=True; cnt=0; bl=0; top=0
                if mn[s]>=lim:
                    cnt=b-a
                    if r>=10: bl=cnt
                    elif r+cnt>=10:
                        bl=cnt
                        for q in range(a-r,a):
                            if yr[q]>=0: nk[mon[q]]+=1; n10[yr[q]]+=1
                    r+=cnt; top=r
                else:
                    for t in range(a,b):
                        if x[t]>=lim:
                            r+=1; cnt+=1
                            if r>top: top=r
                            if r>10: bl+=1
                            elif r==10:
                                for q in range(t-9,t+1):
                                    if yr[q]>=0: nk[mon[q]]+=1; n10[yr[q]]+=1
                        else: r=0
                if y>=0:
                    if top>365: top=365
                    tk[k]+=cnt; ty[y]+=cnt; nk[k]+=bl; n10[y]+=bl
                    if top>ly[y]: ly[y]=top
            if not alg: continue
            for k in range(12):
                R[0,c]+=MD[k]*tk[k]/nd[k]; R[1,c]+=MD[k]*nk[k]/nd[k]
            for y in range(ny):
                R[2,c]+=ly[y]/ny
                if ly[y]>=10: R[3,c]+=1./ny
                if ty[y]>0: R[4,c]+=1./ny
                if anual: T_[c,y]=ty[y]; L_[c,y]=ly[y]; N_[c,y]=n10[y]
    return R,T_,L_,N_
def dias(mon,yr): return np.bincount(mon[yr>=0],minlength=12).astype('f8')
if __name__=='__main__':
    C=pathlib.Path(sys.argv[1]); set_num_threads(int(sys.argv[3])); D=C/'nexbr'
    z=np.load(C/'cel_br.npz'); q=np.load(C/'projbr_in.npz'); src=z['src']; hb=np.flatnonzero(z['wp']>0); ci=z['ci'][hb]; wp=z['wp'][hb]; DEL=z['DEL'][hb].astype('f8'); NM=len(src); cst=np.r_[0,np.cumsum(np.bincount(ci,minlength=NM))]; UF=z['UF']
    lonP,latP=q['lonP'],q['latP']; QF,QP=q['QF25'].astype('f8'),q['QP25'].astype('f8'); RB=np.load(C/'RB.npy',mmap_mode='r')
    dd=np.datetime64('1970-01-01')+np.arange(RB.shape[1]); yE=dd.astype('datetime64[Y]').astype(int)+1970; mE=dd.astype('datetime64[M]').astype(int)%12
    sp=np.flatnonzero(UF=='SP'); a0,a1=cst[sp[0]],cst[sp[-1]+1]; cstS=cst[sp[0]:sp[-1]+2]-a0; DELS=DEL[a0:a1]; ciS=ci[a0:a1]-sp[0]; wpS=wp[a0:a1]; CSP=list(range(2016,2051))
    pop=lambda v: np.bincount(ci,v*wp,NM); popS=lambda v: np.bincount(ciS,v*wpS,len(sp)); ID=np.arange(NM); IS=np.arange(len(sp))
    def obsj(a,b): s=(yE>=a-1)&(yE<=b); return np.asarray(RB[:,s]),mE[s],np.where(yE[s]>=a,yE[s]-a,-1)
    def roda(X,idx,mo,yy,ny,CT,anual=False): return conta(X,idx,mo,yy,ny,cst,CT,dias(mo,yy),MD,anual)
    if sys.argv[2]=='OBS':
        R={}; X=np.asarray(RB)
        for t in THR:
            r,T_,L_,N_=roda(X,src,mE,yE-1970,56,t-DEL,True); assert (N_<=T_).all()
            P=lambda v: np.stack([pop(v[:,j]) for j in range(56)],1).astype('f4')
            R.update({f'ob{int(t)}':P(T_),f'ml{int(t)}':P(L_),f'n{int(t)}':P(N_),f'p{int(t)}':P((L_>=10).astype('f4')),f'q{int(t)}':P((T_>0).astype('f4')),f'cel{int(t)}':T_})
        X,mo,yy=obsj(2006,2025); OF=np.arange(-1,6.51,.5); S=np.zeros((2,3,NM,len(OF)),'f4')
        for i,t in enumerate(THR):
            for j,o in enumerate(OF): r=roda(X,src,mo,yy,20,t-o-DEL)[0]; S[i,0,:,j]=pop(r[0]); S[i,1,:,j]=pop(r[2]); S[i,2,:,j]=pop(r[3])*100
        np.savez(C/'v21_obs.npz',OF=OF,S=S,hb=hb,**R); print('OBS ok',flush=True); sys.exit()
    def geom(m):
        z=np.load(D/f'mask_{m}.npz'); mk,la,lo=z['mask'],z['lat'],z['lon']; lo=np.where(lo>180,lo-360,lo); idx=np.full(mk.shape,-1); idx[mk]=np.arange(mk.sum())
        i=distance_transform_edt(~mk,return_distances=False,return_indices=True); idx=idx[i[0],i[1]]
        fy=np.interp(latP,la,np.arange(len(la))); fx=np.interp(lonP,lo,np.arange(len(lo))); i0=np.floor(fy).astype(int).clip(0,len(la)-2); j0=np.floor(fx).astype(int).clip(0,len(lo)-2); wy=fy-i0; wx=fx-j0
        return np.stack([idx[i0,j0],idx[i0+1,j0],idx[i0,j0+1],idx[i0+1,j0+1]],1),np.stack([(1-wy)*(1-wx),wy*(1-wx),(1-wy)*wx,wy*wx],1).astype('f4')
    def load(m,x,a,b,J,W):
        MM=[];YY=[]; A=[np.load(D/f'{m}_{x}_{y}.npy',mmap_mode='r') for y in range(a,b+1)]; n=[len(q) for q in A]; X=np.empty((NM,sum(n)),'f4'); o=0
        for y,q in zip(range(a,b+1),A):
            interp(np.asarray(q),J,W,X,o); k=len(q); o+=k; assert k in (360,365,366)
            MM.append(np.repeat(np.arange(12),30) if k==360 else (np.datetime64('%d-01-01'%(2001 if k==365 else 2000))+np.arange(k)).astype('datetime64[M]').astype(int)%12); YY.append(np.full(k,y))
        return X,np.concatenate(MM),np.concatenate(YY)
    def junta(H,F,mh,yh,mf,yf,a,b):
        ih=np.flatnonzero((yh>=a-1)&(yh<=b)); iF=np.flatnonzero((yf>=a-1)&(yf<=b)); X=np.concatenate([H[:,ih[0]:ih[-1]+1] if len(ih) else H[:,:0],F[:,iF[0]:iF[-1]+1] if len(iF) else F[:,:0]],1); y=np.r_[yh[ih],yf[iF]]; return X,np.r_[mh[ih],mf[iF]],np.where(y>=a,y-a,-1)
    OX=obsj(1996,2025); OP_=obsj(1970,1994); tudo=lambda r: np.stack([pop(v) for v in r]).astype('f4')
    for m in sys.argv[2].split(','):
        f=C/f'v21_{m}.npz'
        if f.exists(): continue
        t0=time.time(); J,W=geom(m); H,mh,yh=load(m,'historical',1970,2014,J,W); M1=np.zeros((2,5,4,7,NM),'f4'); M2=M1.copy(); CL=np.zeros((2,4,5,len(ci)),'f4'); A1=np.zeros((2,3,4,NM,20),'f4'); A2=np.zeros((2,3,4,NM,30),'f4'); PA=lambda v,n_: np.stack([pop(v[:,j]) for j in range(n_)],1); SPt=np.zeros((2,2,4,35,len(sp)),'f4'); R={}
        for s,x in enumerate(SC):
            F,mf,yf=load(m,x,2015,2060,J,W); Qc=quant(H,F,mh,yh,mf,yf,1996,2025)
            for c in CSP:
                a,b=c-9,c+10; n=c in CEN
                if n: Qp=quant(H,F,mh,yh,mf,yf,a,b); X,mo,yy=junta(H,F,mh,yh,mf,yf,a,b); AL=np.sort(QF+Qp-Qc,axis=-1); w=CEN.index(c)
                else: HS,FS=H[sp],F[sp]; Qp=quant(HS,FS,mh,yh,mf,yf,a,b); X,mo,yy=junta(HS,FS,mh,yh,mf,yf,a,b); AL=np.sort(QF[:,sp]+Qp-Qc[:,sp],axis=-1)
                for i,t in enumerate(THR):
                    if n:
                        z5=c==2050; r,*q3=roda(X,ID,mo,yy,20,corte(Qp,AL,ci,t-DEL),z5); M1[i,:,s,w]=tudo(r); SPt[i,0,s,c-2016]=M1[i,0,s,w][sp]; SPt[i,1,s,c-2016]=M1[i,4,s,w][sp]
                        if c in TG: CL[i,s,TG.index(c)]=r[0]
                        r2,*q4=roda(OX[0],src,OX[1],OX[2],30,corte(QF,AL,ci,t-DEL),z5); M2[i,:,s,w]=tudo(r2)
                        if z5:
                            for h in range(3): A1[i,h,s]=PA(q3[h],20); A2[i,h,s]=PA(q4[h],30)
                    else: r=conta(X,IS,mo,yy,20,cstS,corte(Qp,AL,ciS,t-DELS),dias(mo,yy),MD,False)[0]; SPt[i,0,s,c-2016]=popS(r[0]); SPt[i,1,s,c-2016]=popS(r[4])
            if x=='ssp245':
                Qa=quant(H,F,mh,yh,mf,yf,1970,1994); X,mo,yy=junta(H,F,mh,yh,mf,yf,1996,2025); X2,mo2,yy2=junta(H,F,mh,yh,mf,yf,1970,1994)
                # testes: raw sem ajuste; id referencia; f ida (calibrado em 1970-94); p volta. 1 = ordem dos dias do modelo, 2 = observada
                S_=lambda v: np.sort(v,axis=-1); nada=lambda t: t-DEL
                TS=dict(raw=(X,ID,mo,yy,30,nada),id=(X,ID,mo,yy,30,lambda t: corte(Qc,QF,ci,t-DEL)),f1=(X,ID,mo,yy,30,lambda t: corte(Qc,S_(QP+Qc-Qa),ci,t-DEL)),f2=(OP_[0],src,OP_[1],OP_[2],25,lambda t: corte(QP,S_(QP+Qc-Qa),ci,t-DEL)),
                        p1=(X2,ID,mo2,yy2,25,lambda t: corte(Qa,S_(QF+Qa-Qc),ci,t-DEL)),p2=(OX[0],src,OX[1],OX[2],30,lambda t: corte(QF,S_(QF+Qa-Qc),ci,t-DEL)))
                for i,t in enumerate(THR):
                    for nm,(Y,ix_,a_,b_,ny,f_) in TS.items(): R[f'{nm}_{int(t)}']=tudo(roda(Y,ix_,a_,b_,ny,f_(t))[0])
                del TS
            del F
        np.savez(C/f'v21_{m}.tmp.npz',M1=M1,M2=M2,CL=CL,SP=SPt,A1=A1,A2=A2,**R); os.rename(C/f'v21_{m}.tmp.npz',f); print(time.strftime('%H:%M:%S'),m,round(time.time()-t0),'s',M1[1,0,:,-1].mean(1).round(2),flush=True)
    print('FIM',flush=True)
