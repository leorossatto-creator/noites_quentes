"""Sensibilidade ao tratamento dos 24 dias de 2024 e 2025 com uma hora só nos arquivos municipais do ERA5-Land.

Uso: python a7_tratamento_dos_24_dias.py PASTA PASTA_ARTIGO PASTA_SAIDA

Lê    PASTA          SS.pkl, est_br.npz, cel_br.npz e projbr_in.npz
      PASTA_ARTIGO   a base de a1_base.py, em que cada um dos 24 dias já tem a média dos dias vizinhos
Grava sensibilidade_24_dias.csv e validacao_da_reconstrucao.csv

Três tratamentos:
1. Média dos dias vizinhos, o do artigo.
2. Exclusão: o dia sem dado corta a sequência, e a base ao acaso embaralha só os dias válidos de cada mês. A lacuna fica no lugar.
3. Reconstrução: à média dos vizinhos soma-se a anomalia do dia em relação a essa média, medida nas estações do INMET. A anomalia vem
   de até oito estações, pelo inverso do quadrado da distância, com um peso por região. Os registros das estações vão até 31/08/2025,
   e os cinco últimos dias ficam com a média dos vizinhos.

O peso de cada região é a inclinação, sem constante, entre a anomalia da referência e a das estações nos fins de mês de 2009 a 2023, que
têm dado. Na validação, o peso é calculado sem o ano testado. Os erros são pesados pelos moradores.
Contagens a 20 e 25 °C e decomposição a 25 °C, em médias por morador, sem réplicas. A decomposição usa as trocas de nucleo_estacoes.py,
que aceitam dias sem dado, e com a média dos vizinhos repete a de a3_permutacao_decomposicao.py com diferença de até 0,005 noite."""
import sys
from numba import njit, prange
import nucleo as N
from nucleo_estacoes import *

ENT, ART, SAI = map(pathlib.Path, sys.argv[1:4]); SAI.mkdir(parents=True, exist_ok=True); SIGLA = ['N', 'NE', 'CO', 'SE', 'S']; NOMES = N.REGIOES[1:6]
b = N.Base(ART); RB = np.nan_to_num(np.load(ART / 'RB.npy')).astype('f8')[b.src]; b.src = np.arange(b.n, dtype='i4'); nd = RB.shape[1]; ano, mes, _ = N.calendario(nd); falta = sem_dado(np.datetime64('1970-01-01') + np.arange(nd)); KF = np.flatnonzero(falta)
reg = np.array([N.UF_REGIAO[u] for u in b.uf]); pop = b.pop / b.pop.sum()

# ---- reconstrução pelas estações
z, q = np.load(ENT / 'cel_br.npz'), np.load(ENT / 'projbr_in.npz'); lugar = {int(c): (a, o) for c, a, o in zip(z['MU'].astype(int), q['latP'], q['lonP'])}; LL = np.array([lugar[int(c)] for c in b.cod])
est = pd.read_pickle(ENT / 'SS.pkl').reset_index(drop=True); u = (~est.nome.str.contains('ABROLHOS|NORONHA') & (est.est != '82331')).values; OBS = np.load(ENT / 'est_br.npz')['Sc'].astype('f8')[u]; DIST = distancia(LL[:, :1], LL[:, 1:], est.lat.values.astype(float)[u][None], est.lon.values.astype(float)[u][None])
anomalia = lambda X, k: X[:, k] - (X[:, k - 1] + X[:, k + 1]) / 2 if k + 1 < nd else X[:, k] - X[:, k - 1]
das_estacoes = lambda dias: np.nan_to_num(interp_alvo(np.ascontiguousarray(np.stack([anomalia(OBS, k) for k in dias], 1)), DIST, 0., 8))
fins = [k for k in np.flatnonzero(np.r_[np.diff(mes) != 0, True]) if 39 <= ano[k] <= 53]; V, I = np.stack([anomalia(RB, k) for k in fins], 1), das_estacoes(fins); a_ = ano[fins]
peso = lambda s: np.array([(pop[reg == r, None] * V[reg == r][:, s] * I[reg == r][:, s]).sum() / (pop[reg == r, None] * I[reg == r][:, s] ** 2).sum() for r in range(1, 6)])
FORA = np.zeros_like(V)
for y in np.unique(a_): FORA[:, a_ == y] = peso(a_ != y)[reg - 1][:, None] * I[:, a_ == y]
erro = lambda E, w: float(np.sqrt((w / w.sum() @ E ** 2).mean())); W = peso(a_ > 0); com = np.array([np.isfinite(anomalia(OBS, k)).any() for k in KF]); L = []
for nome, w, p in (('Brasil', pop, np.nan), *((n, np.where(reg == r + 1, pop, 0), W[r]) for r, n in enumerate(NOMES))): e0, e1 = erro(V, w), erro(V - FORA, w); L.append([nome, len(fins), *np.round([e0, e1, (1 - e1 / e0) * 100, p], 3)])
N.grava(pd.DataFrame(L, columns=['regiao', 'fins_de_mes', 'erro_media_dos_vizinhos_C', 'erro_reconstrucao_C', 'reducao_do_erro_pct', 'peso_da_anomalia']), SAI / 'validacao_da_reconstrucao.csv')
REC = RB.copy(); REC[:, KF[com]] += W[reg - 1][:, None] * das_estacoes(KF[com]); print(int(com.sum()), 'dias reconstruídos', flush=True)
EXC = RB.copy(); EXC[:, falta] = np.nan


# ---- base ao acaso com lacuna no fim do mês
@njit
def pr(a, h, n):
    if a > h: return 0.
    r = 1.
    for i in range(a): r *= (h - i) / (n - i)
    return r


# valor esperado de janelas de W dias que começam num mês de n1 dias válidos e h1 noites; com a lacuna, a janela não passa ao mês seguinte
JANELAS = [w for l in N.LS for w in (l, l + 1)]; TB = np.zeros((8, 2, 5, 32, 32, 5))
for i, w in enumerate(JANELAS):
    for n1 in range(27, 32):
        for h1 in range(n1 + 1):
            dentro = (n1 - w + 1) * pr(w, h1, n1); TB[i, 1, n1 - 27, h1] = dentro
            for n2 in range(27, 32):
                for h2 in range(n2 + 1): TB[i, 0, n1 - 27, h1, h2, n2 - 27] = dentro + sum(pr(a, h1, n1) * pr(w - a, h2, n2) for a in range(1, w))


@njit(parallel=True)
def esperado(X, sl, sm, th, cst, wp, TB, LS):       # X município x dia; th célula x mês civil -> município x ano x duração
    n, D = X.shape; ns = sl.max() + 1; out = np.zeros((n, ns // 12, 4)); fim = np.zeros(ns, np.int64)
    for t in range(D): fim[sl[t]] = t
    for i in prange(n):
        nv = np.zeros(ns, np.int64); lac = np.zeros(ns, np.int64)
        for t in range(D): nv[sl[t]] += X[i, t] == X[i, t]
        for s in range(ns): lac[s] = X[i, fim[s]] != X[i, fim[s]]
        for c in range(cst[i], cst[i + 1]):
            h = np.zeros(ns + 1, np.int64)
            for t in range(D): h[sl[t]] += X[i, t] >= th[c, sm[t]]
            for s in range(ns):
                if h[s] == 0: continue
                n2 = nv[s + 1] if s < ns - 1 else 28
                for q in range(4): out[i, s // 12, q] += wp[c] * (LS[q] * TB[2 * q, lac[s], nv[s] - 27, h[s], h[s + 1], n2 - 27] - (LS[q] - 1) * TB[2 * q + 1, lac[s], nv[s] - 27, h[s], h[s + 1], n2 - 27])
    return out


# ---- contagens e decomposição em cada tratamento
S = {1: ano < 20, 2: ano >= 36}; M = {p: mes[s] for p, s in S.items()}; Y = {p: ano[s] - ano[s].min() for p, s in S.items()}; SL = {p: (Y[p] * 12 + M[p]).astype('i8') for p in S}; cheio = np.ones((b.n, 240), bool); red = lambda x: b.regioes(x).mean(1); D = []
for nome, X_ in (('média dos dias vizinhos', RB), ('dias excluídos, sequência interrompida na lacuna', EXC), ('reconstrução por estações do INMET (19 dias) e média dos vizinhos (5 dias)', REC)):
    B = {p: np.ascontiguousarray(X_[:, s]) for p, s in S.items()}; PER = {p: N.Periodo(b, np.nan_to_num(B[p], nan=-999.), M[p], Y[p]) for p in S}; conta = lambda X, p, t: red(b.mede(np.nan_to_num(X, nan=-999.), PER[p], t)); OB = {(t, p): conta(B[p], p, t) for t in (25, 20) for p in (1, 2)}; O, E = {}, {}
    for a, f in product((1, 2), (1, 2)):
        X = compoe(B[a], B[a], B[f], SL[a], M[a], 240, -1, cheio) if a != f else B[a]; O[(a, a, f)] = conta(X, a, 25); E[(a, f)] = red(esperado(np.ascontiguousarray(X, dtype='f4').astype('f8'), SL[a], M[a], b.TH[25].astype('f8'), b.cst, b.wp, TB, np.array(N.LS)))
        o = 3 - a; O[(o, a, f)] = np.mean([conta(compoe(B[o], B[a], B[f], SL[a], M[a], 240, s, cheio), a, 25) for s in (0, 4, 8, 12, 16)], 0)
    Z = {k: O[k][:, 2:] - E[k[1:]] for k in N.CENARIOS}; c = N.shapley(Z); x1, x2 = Z[(1, 1, 1)], Z[(2, 2, 2)]
    for t in (25, 20):
        for g, r in enumerate(N.REGIOES[:6]):
            for j, m in enumerate(N.MEDIDAS): D.append([t, r, m, nome, OB[t, 1][g, j], OB[t, 2][g, j], *([x1[g, j - 2], x2[g, j - 2], x2[g, j - 2] - x1[g, j - 2], *(c[i][g, j - 2] for i in (2, 1, 0))] if t == 25 and j > 1 else [np.nan] * 6)])
    print(nome, 'pronto', flush=True)
N.grava(pd.DataFrame(D, columns=['limiar_C', 'regiao', 'medida', 'tratamento', 'media_1970_1989', 'media_2006_2025', 'excesso_1970_1989', 'excesso_2006_2025', 'mudanca', 'frequencia', 'distribuicao_entre_anos', 'ordem_dos_dias']).round(4), SAI / 'sensibilidade_24_dias.csv')
