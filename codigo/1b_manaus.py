"""Nível da referência em Manaus, a partir de três registros confiáveis.

Uso: python 1b_manaus.py PASTA PASTA_DADOS PASTA_MANAUS

A estação convencional de Manaus (INMET 82331), que o nível do BR-DWGD acompanha, salta de 1,1 a 1,7 °C entre 2008 e 2011
em relação ao ERA5-Land, à estação automática (A101) e aos aeroportos SBEG e SBMN. Aqui o nível passa a vir dos três últimos.

Lê    PASTA         RB.npy, cel_br.npz, projbr_in.npz, nexbr/
      PASTA_DADOS   manaus_registros_diarios.csv, mínima diária de A101 (°C) e dos aeroportos (°F, como na fonte da NOAA)
Grava PASTA_MANAUS  as mesmas entradas de 2_noites_quentes.py para cinco linhas: 0 Manaus antes da correção (conferência),
                    1 a 3 as células com registro próprio (A101, SBEG, SBMN) e 4 as demais células
                    pesos.npz: moradores de cada linha, células e deslocamentos

1. Mínimas dos aeroportos: ruído uniforme de meio grau, porque chegam em graus inteiros, e menos 0,19 °C, a diferença média
   entre a mínima das horas cheias e a mínima do dia em A101.
2. Ajuste por 100 quantis, por mês com os dois vizinhos, entre a referência e cada registro, nos mesmos dias. É feito em
   separado até 2009 e a partir de 2010, porque a diferença muda nessa época. A101 entra a partir de 2005.
3. Os 24 dias sem dado do ERA5-Land em 2024 e 2025 ficam fora dos quantis e recebem a média dos dias vizinhos.
4. As células com registro seguem o próprio registro. As outras seguem a média dos três ajustes, com o desvio mensal de cada uma."""
import numpy as np, pandas as pd, sys, pathlib, os
from comum import sem_dado, preenche

ENT, DAD, SAI = map(pathlib.Path, sys.argv[1:4]); SAI.mkdir(parents=True, exist_ok=True)
MANAUS, LOCAIS = 1302603, {'A101': 33373, 'SBEG': 32982, 'SBMN': 33374}      # chave da célula de 0,1° de cada registro
HORARIA = 0.19198312236286919
z = np.load(ENT / 'cel_br.npz'); RB = np.load(ENT / 'RB.npy', mmap_mode='r'); nd = RB.shape[1]
im = int(np.flatnonzero(z['MU'].astype(int) == MANAUS)[0]); cel = np.flatnonzero(z['ci'] == im); DEL = z['DEL'].astype('f8'); wp = z['wp'][cel]
dia = np.datetime64('1970-01-01') + np.arange(nd); ano = dia.astype('datetime64[Y]').astype(int) + 1970; mes = dia.astype('datetime64[M]').astype(int) % 12
falta = sem_dado(dia); ref = np.asarray(RB[z['src'][im]], float); TQ = (np.arange(100) + .5) / 100

d = pd.read_csv(DAD / 'manaus_registros_diarios.csv', sep=';', decimal=',', encoding='utf-8-sig')
j = (np.array(d.data.tolist(), 'datetime64[D]') - dia[0]).astype(int); serie = {}
for k in d.columns[1:]: x = np.full(nd, np.nan); x[j] = d[k].values.astype(float); serie[k[:4]] = (x - 32) / 1.8 if k.endswith('_F') else x
r = np.random.default_rng(20261225)
for k in ('SBEG', 'SBMN'): serie[k] = serie[k] + r.uniform(-.5, .5, nd) - HORARIA
serie['A101'] = np.where(ano >= 2005, serie['A101'], np.nan)


def calibra(x, a, b):                              # quantis da referência e do registro, nos mesmos dias
    X, Y = [], []
    for m in range(12):
        k = np.isin(mes, [(m - 1) % 12, m, (m + 1) % 12]) & (ano >= a) & (ano <= b) & np.isfinite(x) & ~falta; X.append(np.quantile(ref[k], TQ)); Y.append(np.quantile(x[k], TQ))
    return np.array(X), np.array(Y)


def aplica(X, Y):
    o = np.empty(nd)
    for m in range(12): k = mes == m; o[k] = ref[k] + np.interp(ref[k], X[m], Y[m] - X[m])
    return o


chave = {int(c): i for i, c in zip(cel, z['ck'][cel])}; CAL = [{k: calibra(serie[k], a, b) for k in LOCAIS} for a, b in ((1970, 2009), (2010, 2025))]
une = lambda f: np.where(ano <= 2009, aplica(*f(CAL[0])), aplica(*f(CAL[1])))
novas = {k: une(lambda q: q[k]) for k in LOCAIS}


def media(q):                                      # média dos três ajustes, sem o deslocamento da célula de cada registro
    X = np.mean([q[k][0] for k in LOCAIS], 0); return X, X + np.mean([q[k][1] - q[k][0] - DEL[chave[c]][:, None] for k, c in LOCAIS.items()], 0)


novas['demais'] = une(media)
R = np.stack([np.asarray(RB[z['src'][im]], 'f4')] + [novas[k].astype('f4') for k in (*LOCAIS, 'demais')]); preenche(R, falta); np.save(SAI / 'RB.npy', R.astype(RB.dtype))
resto = np.array([i for i in range(len(cel)) if int(z['ck'][cel[i]]) not in LOCAIS.values()]); n, nr = len(cel), len(resto)
ci = np.r_[np.zeros(n, z['ci'].dtype), 1, 2, 3, np.full(nr, 4)].astype(z['ci'].dtype)
np.savez(SAI / 'cel_br.npz', ci=ci, ck=np.r_[z['ck'][cel], 0, 1, 2, z['ck'][cel][resto]], cst=np.r_[0, np.cumsum(np.bincount(ci, minlength=5))], wa=np.ones(len(ci)),
         wp=np.r_[wp, 1, 1, 1, wp[resto] / wp[resto].sum()].astype(wp.dtype), hab=np.ones(len(ci), z['hab'].dtype), DEL=np.vstack([z['DEL'][cel], np.zeros((3, 12), z['DEL'].dtype), z['DEL'][cel][resto]]),
         PT=np.ones(5), MU=np.array([MANAUS, 1, 2, 3, 4]), src=np.arange(5), grp=np.arange(5), gx=np.zeros(5), gy=np.zeros(5), UF=np.array(['AM', 'BA', 'SP', 'PR', 'GO']), NOME=np.array(['Manaus antes', *LOCAIS, 'demais']))


def quantis(a, b):
    out = np.zeros((12, 5, 200)); T = (np.arange(200) + .5) / 200
    for m in range(12):
        x = np.sort(R[:, (mes == m) & (ano >= a) & (ano <= b) & ~falta], 1); k = x.shape[1]; h = np.clip(T * k - .5, 0, k - 1); i = h.astype(int); out[m] = x[:, i] * (1 - h + i) + x[:, np.minimum(i + 1, k - 1)] * (h - i)
    return out


p = np.load(ENT / 'projbr_in.npz'); QF, QP = quantis(1996, 2025), quantis(1970, 1994)
np.savez(SAI / 'projbr_in.npz', ci=ci, cst=np.r_[0, np.cumsum(np.bincount(ci, minlength=5))], DEL=np.vstack([z['DEL'][cel], np.zeros((3, 12), z['DEL'].dtype), z['DEL'][cel][resto]]), wp=np.r_[wp, 1, 1, 1, wp[resto] / wp[resto].sum()].astype(wp.dtype),
         lonP=np.repeat(p['lonP'][im], 5), latP=np.repeat(p['latP'][im], 5), QF25=QF, QP25=QP, QF20=QF, QP20=QP)
if not (SAI / 'nexbr').exists(): os.symlink((ENT / 'nexbr').resolve(), SAI / 'nexbr')
w = np.array([wp[z['ck'][cel] == c].sum() for c in LOCAIS.values()] + [wp[resto].sum()], float)
np.savez(SAI / 'pesos.npz', W=w, im=im, cel=cel, resto=resto, locais=np.array([chave[c] for c in LOCAIS.values()]))
print('Manaus: moradores por linha', dict(zip((*LOCAIS, 'demais'), w.round(3))))
