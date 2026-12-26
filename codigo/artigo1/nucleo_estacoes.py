"""Contagens e trocas em séries de estações, com falhas. Usado pelos programas a4 e a5.

Um dia sem dado interrompe a sequência. As matrizes são estação x dia, com NaN nas falhas, e os meses de cada ano são numerados em
sequência (sl). Medidas: noites, maior sequência e noites em sequências de 5, 7, 10 e 14 ou mais."""
import numpy as np, pandas as pd, pathlib, sys, warnings
from numba import njit, prange
from itertools import permutations, product
sys.path.insert(1, str(pathlib.Path(__file__).resolve().parents[1]))
from comum import sem_dado, preenche

warnings.filterwarnings('ignore', category=RuntimeWarning)
LS = np.array([5, 7, 10, 14]); MEDIDAS = ['noites por ano', 'maior sequência', '5 ou mais', '7 ou mais', '10 ou mais', '14 ou mais']; CENARIOS = [(o, a, f) for o in (1, 2) for a in (1, 2) for f in (1, 2)]


@njit
def pr(a,h,n):
    if a>h: return 0.0
    r=1.0
    for i in range(a): r*=(h-i)/(n-i)
    return r
@njit(parallel=True)
def metr(X,sl,yr,ny,thr,L):          # observado (6 medidas) e valor esperado das quatro últimas com os dias válidos de cada mês embaralhados: medida x estação x ano
    N,D=X.shape; out=np.zeros((6,N,ny)); esp=np.zeros((4,N,ny)); ns=sl.max()+1
    for i in prange(N):
        h=np.zeros(ns,np.int64); n=np.zeros(ns,np.int64); r=0
        for t in range(D):
            if X[i,t]==X[i,t]: n[sl[t]]+=1
            if X[i,t]>=thr:
                h[sl[t]]+=1; r+=1; y=yr[t]; out[0,i,y]+=1
                if r>out[1,i,y]: out[1,i,y]=min(r,365)
                for q in range(4):
                    if r>L[q]: out[2+q,i,y]+=1
                    elif r==L[q]:
                        for s in range(t-L[q]+1,t+1): out[2+q,i,yr[s]]+=1
            else: r=0
        val=0
        for t in range(D):
            val=val+1 if X[i,t]==X[i,t] else 0
            s1=sl[t]
            if h[s1]==0: continue
            for q in range(4):
                for e in range(2):
                    W=L[q]+e
                    if val<W: continue
                    b=0
                    while b<W and t-b>=0 and sl[t-b]==s1: b+=1
                    a=W-b; p=pr(b,h[s1],n[s1])
                    if a>0:
                        s0=sl[t-b]; p*=pr(a,h[s0],n[s0]) if sl[t-W+1]==s0 else 0.0
                    esp[q,i,yr[t]]+=p*(L[q] if e==0 else -(L[q]-1))
    return out,esp
@njit(parallel=True)
def compoe(Ao,Aa,Af,sl,mo,ns,salto,okS):      # ordem dentro do mês de Ao, distribuição entre os anos de Aa, valores de Af; okS: meses com dados suficientes; salto < 0: a ordem própria
    N,D=Aa.shape; Y=np.full((N,D),np.nan); ini=np.zeros(ns+1,np.int64); 
    for t in range(D): ini[sl[t]+1]=t+1
    for i in prange(N):
        for k in range(12):
            ia=np.zeros(D,np.int64); na=0; nf=0; vf=np.empty(D)
            for t in range(D):
                if mo[t]==k:
                    if Aa[i,t]==Aa[i,t]: ia[na]=t; na+=1
                    if Af[i,t]==Af[i,t]: vf[nf]=Af[i,t]; nf+=1
            if na==0 or nf<2: continue
            va=np.empty(na); 
            for j in range(na): va[j]=Aa[i,ia[j]]
            vf=np.sort(vf[:nf]); od=np.argsort(va); X=np.empty(na)
            for r in range(na):
                p=(r+.5)/na*nf-.5; p=min(max(p,0.0),nf-1.0); j=min(int(p),nf-2); X[od[r]]=vf[j]+(vf[j+1]-vf[j])*(p-j)
            cand=np.empty(ns,np.int64); nc=0
            for s in range(ns):
                if s%12==k and okS[i,s]: cand[nc]=s; nc+=1
            c=0
            j=0; kk=0
            while j<na:
                s=sl[ia[j]]; e=j
                while e<na and sl[ia[e]]==s: e+=1
                m=e-j; vv=np.sort(X[j:e])
                if salto<0 or nc==0: ch=va[j:e].copy()       # ordem própria
                else:
                    so=cand[(kk+salto)%nc]; b=ini[so]; ch=np.empty(m)
                    for q in range(m):
                        d=min(ia[j+q]-ini[s],ini[so+1]-1-b); v=Ao[i,b+d]; g=1
                        while not v==v:                  # dia sem dado na fonte da ordem: o dia válido mais próximo
                            if b+d-g>=b and Ao[i,b+d-g]==Ao[i,b+d-g]: v=Ao[i,b+d-g]+1e-3*g
                            elif b+d+g<ini[so+1] and Ao[i,b+d+g]==Ao[i,b+d+g]: v=Ao[i,b+d+g]-1e-3*g
                            g+=1
                        ch[q]=v
                oo=np.argsort(ch)
                for q in range(m): Y[i,ia[j+oo[q]]]=vv[q]
                j=e; kk+=1
    return Y
@njit(parallel=True)
def poe(V,O,sl,ns):         # valores V na ordem dos dias de O, dentro de cada mês de cada ano
    N,D=V.shape; Y=np.full((N,D),np.nan); ini=np.zeros(ns+1,np.int64)
    for t in range(D): ini[sl[t]+1]=t+1
    for i in prange(N):
        for s in range(ns):
            ix=np.empty(31,np.int64); m=0
            for t in range(ini[s],ini[s+1]):
                if V[i,t]==V[i,t] and O[i,t]==O[i,t]: ix[m]=t; m+=1
            if m==0: continue
            v=np.sort(V[i][ix[:m]]); o=np.argsort(O[i][ix[:m]])
            for q in range(m): Y[i,ix[o[q]]]=v[q]
    return Y

@njit(parallel=True)
def metr_o(X,yr,ny,thr,L):
    N,D=X.shape; out=np.zeros((4,N,ny))
    for i in prange(N):
        r=0
        for t in range(D):
            if X[i,t]>=thr:
                r+=1
                if r>=L[0]:
                    for q in range(4):
                        if r>L[q]: out[q,i,yr[t]]+=1
                        elif r==L[q]:
                            for s in range(t-L[q]+1,t+1): out[q,i,yr[s]]+=1
            else: r=0
    return out
PRT=np.zeros((17,32,32))
for a_ in range(17):
    for n_ in range(1,32):
        for h_ in range(n_+1): PRT[a_,h_,n_]=pr(a_,h_,n_)
@njit(parallel=True)
def metr_e(X,sl,yr,ny,thr,L,PRT,ns):
    N,D=X.shape; esp=np.zeros((4,N,ny))
    for i in prange(N):
        h=np.zeros(ns,np.int64); n=np.zeros(ns,np.int64)
        for t in range(D):
            if X[i,t]==X[i,t]: n[sl[t]]+=1
            if X[i,t]>=thr: h[sl[t]]+=1
        val=0; pos=0
        for t in range(D):
            val=val+1 if X[i,t]==X[i,t] else 0
            s1=sl[t]; pos=pos+1 if t>0 and sl[t-1]==s1 else 1
            if h[s1]==0 or val<L[0]: continue
            for q in range(4):
                for e in range(2):
                    W=L[q]+e
                    if val<W: continue
                    b=min(W,pos); p=PRT[b,h[s1],n[s1]]
                    if W>b: s0=s1-1; p*=PRT[W-b,h[s0],n[s0]]
                    if p>0: esp[q,i,yr[t]]+=p*(L[q] if e==0 else -(L[q]-1))
    return esp

@njit(parallel=True)
def emb_(X,sl,sem):
    Y=X.copy(); N,D=X.shape
    for i in prange(N):
        np.random.seed(sem+i*13); a=0
        while a<D:
            b=a
            while b<D and sl[b]==sl[a]: b+=1
            q=np.empty(b-a,np.int64); n=0
            for t in range(a,b):
                if X[i,t]==X[i,t]: q[n]=t; n+=1
            for u in range(n-1,0,-1): j=int(np.random.random()*(u+1)); w=Y[i,q[u]]; Y[i,q[u]]=Y[i,q[j]]; Y[i,q[j]]=w
            a=b
    return Y

@njit(parallel=True)
def interp_fora(An,dist,rmin,kmax,D):        # ordem interpolada: média das anomalias das kmax estações mais próximas além de rmin km, pelo inverso do quadrado da distância
    N=An.shape[0]; Y=np.full((N,D),np.nan); dm=np.full((N,),np.nan)
    for i in prange(N):
        od=np.argsort(dist[i]); sd=0.0; nd_=0
        for t in range(D):
            if An[i,t]!=An[i,t]: continue
            s=0.0; w=0.0; k=0
            for j in od:
                if dist[i,j]<rmin or j==i: continue
                if dist[i,j]>1500: break
                v=An[j,t]
                if v==v:
                    p=1/(dist[i,j]+1.0)**2; s+=p*v; w+=p; k+=1
                    if k==1: sd+=dist[i,j]; nd_+=1
                    if k==kmax: break
            if k>0: Y[i,t]=s/w
        if nd_: dm[i]=sd/nd_
    return Y,dm

@njit(parallel=True)
def interp_alvo(An,dist,rmin,kmax):      # ordem interpolada das estações do INMET no ponto do aeroporto, sem as estações a menos de rmin km
    M,N=dist.shape; D=An.shape[1]; Y=np.full((M,D),np.nan)
    for i in prange(M):
        od=np.argsort(dist[i])
        for t in range(D):
            s=0.0; w=0.0; k=0
            for j in od:
                if dist[i,j]<rmin: continue
                if dist[i,j]>1500: break
                v=An[j,t]
                if v==v:
                    p=1/(dist[i,j]+1.0)**2; s+=p*v; w+=p; k+=1
                    if k==kmax: break
            if k>0: Y[i,t]=s/w
    return Y


def distancia(a1, o1, a2, o2): a1, o1, a2, o2 = map(np.radians, (a1, o1, a2, o2)); return 6371 * 2 * np.arcsin(np.sqrt(np.sin((a1 - a2) / 2) ** 2 + np.cos(a1) * np.cos(a2) * np.sin((o1 - o2) / 2) ** 2))


def media_valida(M, V): return np.nanmean(np.where(V, M, np.nan), -1)      # média dos anos completos


def caixas(la, lo): return pd.factorize(pd.Series([f'{int(np.floor(a / 5))}_{int(np.floor(o / 5))}' for a, o in zip(la, lo)]))[0]      # caixas de 5° por 5°


def shapley(E):
    c = np.zeros((3,) + E[(1, 1, 1)].shape)
    for p in permutations(range(3)):
        k = [1, 1, 1]
        for i in p: antes = E[tuple(k)]; k[i] = 2; c[i] += (E[tuple(k)] - antes) / 6
    return c


class Dados:
    """Estações do INMET (SS.pkl e est_br.npz), a referência e as duas grades que emprestam a ordem dos dias."""

    def __init__(s, pasta):
        s.pasta = p = pathlib.Path(pasta); s.est = pd.read_pickle(p / 'SS.pkl').reset_index(drop=True); s.obs = np.load(p / 'est_br.npz')['Sc'].astype('f8'); s.z = np.load(p / 'cel_br.npz'); s.la, s.lo = s.est.lat.values.astype(float), s.est.lon.values.astype(float)
        d = np.datetime64('1970-01-01') + np.arange(s.obs.shape[1]); m = d.astype('datetime64[M]'); s.ano, s.mes, s.dia = d.astype('datetime64[Y]').astype(int), m.astype(int) % 12, (d - m).astype(int)
        # Abrolhos e Noronha ficam no mar, e a convencional de Manaus (82331) tem registro não homogêneo
        s.terra = ~s.est.nome.str.contains('ABROLHOS|Abrolhos|NORONHA|Noronha').values; s.usa = s.terra & (s.est.est.values != '82331'); s.completo = np.stack([np.isfinite(s.obs[:, s.ano == y]).sum(1) >= 350 for y in range(56)], 1)

    def grade(s, arquivo, municipio):               # série da grade no município de cada ponto; os dias sem dado do ERA5-Land recebem a média dos vizinhos
        A = np.load(s.pasta / arquivo, mmap_mode='r'); X = np.full((len(municipio), len(s.ano)), np.nan); X[:, :A.shape[1]] = np.asarray(A[s.z['src'][municipio]])
        return preenche(X, sem_dado(np.datetime64('1970-01-01') + np.arange(X.shape[1]))) if arquivo == 'era_mean.npy' else X

    def referencia(s, i):                           # referência na célula da estação, sem a correção de Manaus
        A = np.load(s.pasta / 'RB.npy', mmap_mode='r'); return np.asarray(A[s.z['src'][s.est.m.values[i]]]).astype(float) + s.z['DEL'][s.est.cel.values[i].astype(int)][:, s.mes]

    def anomalias(s, k, usa):                       # tira a média de cada mês civil no período k
        X = np.where(usa[:, None], s.obs, np.nan)[:, k]; m = s.mes[k]
        for c in range(12): X[:, m == c] -= np.nanmean(X[:, m == c], 1, keepdims=True)
        return np.ascontiguousarray(X)


def grava(df, arquivo): df.to_csv(arquivo, index=False, sep=';', decimal=',', encoding='utf-8-sig'); print(pathlib.Path(arquivo).name, len(df), 'linhas', flush=True)
