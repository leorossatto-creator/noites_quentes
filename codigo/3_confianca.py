"""Margem típica e nível de confiança de cada município.

Uso: python 3_confianca.py PASTA

Lê    saídas de 2_noites_quentes.py (com Manaus corrigida por 2b_junta_manaus.py), RB.npy, cel_br.npz
      manaus_estacoes.npz  referência corrigida no lugar das estações de Manaus
      SS.pkl e est_br.npz  tabela das 723 estações do INMET e mínima diária de cada uma (cadernos/preparacao.ipynb)
Grava confianca.npz        [medida, período, município]; medidas: noites 20, noites 25, sequência 20, sequência 25;
                           períodos: 1970-89, 2006-25 e as 20 combinações de cenário e ano-alvo
      MG margem típica, K nível (0 muito baixa a 4 muito alta), AC modelos com aumento, SN mudança por meio grau;
      MG1, K1 e AC1 são os mesmos campos com a sequência na ordem dos dias dos modelos (M1).
      EST e PAN são o valor de cada estação e o do painel no lugar dela, em 2009-25 [medida, estação]; USA marca as estações
      que entram na curva. Ficam fora Abrolhos, no mar, e a convencional de Manaus (82331), com salto por volta de 2010.

1. Em cada estação, o desvio entre painel e estação (2009-25) é comparado com a sensibilidade local, isto é,
   quantas noites mudam quando a mínima muda meio grau. A curva é a média do desvio em 14 faixas, não decrescente.
2. A margem de um município é o valor da curva na sensibilidade dele, ou o desvio medido na estação, se maior.
3. Nas projeções, soma-se em quadratura o erro do teste em período separado. É uma regra prática.
4. O nível compara margem e valor (mínimo 5): até 5%, 15%, 35% e 70%. Margem de até uma noite dá ao menos média.
5. Com mudança de uma noite ou mais, menos de 10 modelos na mesma direção limitam o nível a média, e menos de 8, a baixa."""
import numpy as np, pandas as pd, sys
from numba import njit
from comum import *

D = Resultados(sys.argv[1]); C = D.pasta; N = len(D.cod)
OFF = D.obs['OF']                       # deslocamentos de temperatura em que as contagens de 2006-25 foram refeitas
CORTES = (.05, .15, .35, .70)


@njit
def sequencia(x, falta, ano, na, limiar):          # maior sequência de cada ano; dia sem dado interrompe
    ml = np.zeros(na); r = 0
    for t in range(len(x)):
        if falta[t]: r = 0; continue
        if x[t] >= limiar:
            r += 1; ml[ano[t]] = max(ml[ano[t]], min(r, 365))
        else: r = 0
    return ml


def curva(s, e, faixas=14):                        # desvio médio por faixa de sensibilidade, não decrescente
    o = np.argsort(s, kind='stable'); s, e = s[o], e[o]; g = np.array_split(np.arange(len(s)), faixas)
    S = np.array([s[i].mean() for i in g]); B = []
    for i in g:
        B.append([e[i].mean(), len(i), 1])
        while len(B) > 1 and B[-2][0] > B[-1][0]:
            b = B.pop(); a = B.pop(); B.append([(a[0] * a[1] + b[0] * b[1]) / (a[1] + b[1]), a[1] + b[1], a[2] + b[2]])
    Y = np.concatenate([[b[0]] * b[2] for b in B])
    return np.r_[S, S[-1] * 1.5 + 1], np.r_[Y, Y[-1] * 1.35]


def nivel(E, V):
    k = 4 - np.digitize(E / np.maximum(V, 5), CORTES, right=True)
    return np.where((E <= 1) & (k < 2), 2, k)


# --- estações: painel no mesmo local e nos mesmos dias, 2009-25
est = pd.read_pickle(C / 'SS.pkl'); Sc = np.load(C / 'est_br.npz')['Sc']; RB = np.load(C / 'RB.npy', mmap_mode='r'); DEL = np.load(C / 'cel_br.npz')['DEL']
dia = np.datetime64('1970-01-01') + np.arange(RB.shape[1]); ano = dia.astype('datetime64[Y]').astype(int) + 1970; mes = dia.astype('datetime64[M]').astype(int) % 12
q = ano >= 2009; painel = (np.asarray(RB[D.ref[est.m.values]]) + DEL[est.cel.values][:, mes].astype('f4')); mao = np.load(C / 'manaus_estacoes.npz'); painel[mao['estacao']] = mao['painel']; painel = painel[:, q]; Sc = Sc[:, q]; y = ano[q] - 2009; ny = y.max() + 1
usa = ~est.nome.str.contains('ABROLHOS|Abrolhos').values & (est.est.values != '82331'); mun = est.m.values.astype(int); tem = ~np.isnan(Sc)


def anual(x, falta, limiar):                       # só anos com 350 dias válidos ou mais
    a = sequencia(x, falta, y, ny, limiar); a[np.bincount(y[~falta], minlength=ny) < 350] = np.nan; return a


CURVA, MEDIDO, EST, PAN, SENS = [], [], [], [], []                             # por medida: curva e desvio medido em cada município com estação
for tipo in ('noites', 'sequência'):
    for t in LIMIARES:
        if tipo == 'noites':
            f = lambda x: ((x >= t) & tem).sum(1) / tem.sum(1) * 365.25
            o, p, s = f(Sc), f(painel), (f(painel + .5) - f(painel - .5)) / 2
        else:
            o, p, s = np.full((3, len(est)), np.nan)
            for i in range(len(est)):
                v = Sc[i].astype('f8'); falta = np.isnan(v); a = anual(np.where(falta, 0, v), falta, float(t))
                if np.isfinite(a).sum() < 3: continue
                x = painel[i].astype('f8'); b, hi, lo = [np.nanmean(anual(x + d, falta, float(t))) for d in (0, .5, -.5)]; o[i], p[i], s[i] = np.nanmean(a), b, (hi - lo) / 2
        e = np.abs(p - o); k = usa & np.isfinite(o); CURVA.append(curva(s[k], e[k]))
        d = np.full(N, np.nan); m = pd.Series(e[k]).groupby(mun[k]).mean(); d[m.index] = m.values; MEDIDO.append(d); EST.append(o); PAN.append(p); SENS.append(s)


# --- municípios
def sensibilidade(X, V):                           # meio grau em torno da temperatura em que a contagem vale V
    out = np.full(N, np.nan)
    for g in np.flatnonzero(np.isfinite(V)):
        x = X[g]; d = np.interp(V[g], x + np.arange(len(OFF)) * 1e-6, OFF); out[g] = (np.interp(d + .5, OFF, x) - np.interp(d - .5, OFF, x)) / 2
    return out


def municipios(j, X, obs, proj, T):                # proj [modelo, cenário, alvo, município]
    prev = lambda V: np.interp(sensibilidade(X, V), *CURVA[j]); dv = MEDIDO[j]; v0, v1 = obs[:, P1].mean(1), obs[:, P2].mean(1); e1 = prev(v1)
    extra = lambda e: np.where(np.isfinite(dv) & (dv > e1), (dv - e1) * np.minimum(1, e / np.maximum(e1, 1e-9)), 0)
    M = np.full((22, N), np.nan); K = np.zeros((22, N), int); A = np.zeros((20, N), int)
    M[1] = e1 + extra(e1); K[1] = nivel(M[1], v1); e0 = prev(v0); M[0] = e0 + extra(e0); K[0] = np.minimum(nivel(M[0], v0), K[1])
    for i, (s, a) in enumerate(COMBINACOES):
        x = proj[:, s, a]; V = np.median(x, 0); e = prev(V); M[2 + i] = np.sqrt((e + extra(e)) ** 2 + T ** 2); k = nivel(M[2 + i], V)
        A[i] = (x > v1).sum(0); acordo = np.where(V >= v1, A[i], (x < v1).sum(0)); muda = np.abs(V - v1) >= 1
        k = np.where(muda & (acordo < 8), np.minimum(k, 1), np.where(muda & (acordo < 10), np.minimum(k, 2), k)); K[2 + i] = np.minimum(k, K[1])
    return M, K, A, sensibilidade(X, v1)


def erro_teste(ida, volta, obs): return (np.abs(ida - obs[:, 26:].mean(1)) + np.abs(volta - obs[:, :25].mean(1))) / 2


def tudo(M, n):                                    # M: M1 ou M2 para as sequências; n: '1' ou '2' nos nomes dos testes
    R = []
    for j in range(4):
        i, t = j % 2, LIMIARES[j % 2]; seq = j > 1; obs = D.obs[f'ml{t}' if seq else f'ob{t}']
        P = M[:, i, 2, :, 2:] if seq else D.M1[:, i, 0, :, 2:]; c, k = (n, 2) if seq else ('1', 0)
        R.append(municipios(j, D.obs['S'][i, 1 if seq else 0], obs, P, erro_teste(D.teste[f'f{c}_{t}'][k], D.teste[f'p{c}_{t}'][k], obs)))
    MG, K, AC, SN = [np.stack(x) for x in zip(*R)]; K[:, :, ~D.valido] = 0
    for i in range(2): K[2 + i] = np.minimum(K[2 + i], K[i])      # a sequência não passa do nível do total
    return MG, K, AC, SN


MG, K, AC, SN = tudo(D.M2, '2'); MG1, K1, AC1, _ = tudo(D.M1, '1')
com_estacao = np.isin(np.arange(N), mun[usa])
np.savez_compressed(C / 'confianca.npz', MG=MG, K=K.astype('u1'), AC=AC.astype('u1'), SN=SN, MG1=MG1, K1=K1.astype('u1'), AC1=AC1.astype('u1'), com_estacao=com_estacao, EST=np.stack(EST), PAN=np.stack(PAN), SENS=np.stack(SENS), USA=usa)
print('confiança gravada', K.shape)
