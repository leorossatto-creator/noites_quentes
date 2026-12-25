"""Teste de permutação e decomposição em três fatores, médias nacionais e regionais.

Uso: python a3_permutacao_decomposicao.py PASTA_ARTIGO PASTA_REPLICAS PASTA_SAIDA

Lê    a base (a1_base.py) e nacional_ordem_era5land.npz e nacional_ordem_br_dwgd.npz, as réplicas de a2_replicas.py
Grava medias_por_morador.csv, permutacao_series_anuais.csv, permutacao_excesso.csv, decomposicao_cenarios.csv,
      decomposicao_tres_fatores.csv e ordem_dos_dias_media_nacional.csv

Permutação: o valor esperado ao acaso é a média sobre todas as ordens possíveis dos dias dentro de cada mês de cada ano. Para noites em
sequências de L ou mais ele é exato. Para a maior sequência, é a média de séries embaralhadas (40 a 25 °C, 10 a 20 °C e 12 na
ordem do BR-DWGD). Excesso é o observado menos o esperado.
Decomposição: cada série contrafactual combina a frequência (F), a distribuição entre os anos (A) e a ordem dos dias (O) de períodos
diferentes, na média de cinco pareamentos de anos (três com o BR-DWGD). A contribuição é o valor de Shapley.
Intervalos de 95%: réplicas de a2 a 25 °C; a 20 °C e nas médias, 20.000 sorteios de blocos de quatro anos dos valores anuais."""
import numpy as np, pandas as pd, sys
from nucleo import *

b = Base(sys.argv[1]); REP, SAI = pathlib.Path(sys.argv[2]), pathlib.Path(sys.argv[3]); SAI.mkdir(parents=True, exist_ok=True)
RB, BR = np.nan_to_num(np.load(b.pasta / 'RB.npy')), np.nan_to_num(np.load(b.pasta / 'br_mean.npy')); ano, mes, _ = calendario(RB.shape[1]); ate23 = (ano >= 36) & (ano < 54)
periodo = lambda s, ordem='era': Periodo(b, RB[:, s], mes[s], ano[s], BR[:, np.flatnonzero(s)] if ordem == 'br' else None)
med = lambda X, p, t: b.regioes(b.mede(X, p, t)).mean(1)


def cenarios(p, t, saltos, nsort):                  # observado nos oito cenários e esperado nas quatro bases: região x medida
    O, E = {}, {}
    for a, f in product((1, 2), (1, 2)):
        X = b.compoe(p[a], p[a], p[f], meses_da_ordem(p[a], p[a])); o, e = b.mede(X, p[a], t, True); O[(a, a, f)] = b.regioes(o).mean(1)
        maior = np.mean([med(b.embaralha(X, p[a], 1000 * (q + 1)), p[a], t)[:, 1] for q in range(nsort)], 0); E[(a, f)] = np.c_[O[(a, a, f)][:, 0], maior, b.regioes(e).mean(1)]
        o_ = 3 - a; O[(o_, a, f)] = np.mean([med(b.compoe(p[o_], p[a], p[f], meses_da_ordem(p[a], p[o_], s)), p[a], t) for s in saltos], 0)
    return O, E


pe = {1: periodo(ano < 20), 2: periodo(ano >= 36)}; pb = {1: periodo(ano < 20, 'br'), 2: periodo(ate23, 'br')}
R = {('ERA5-Land', 25): cenarios(pe, 25, (0, 4, 8, 12, 16), 40), ('ERA5-Land', 20): cenarios(pe, 20, (0, 4, 8, 12, 16), 10), ('BR-DWGD', 25): cenarios(pb, 25, (0, 4, 8), 12)}
r = np.random.default_rng(44); blocos = lambda n: ((r.integers(0, 20, (n, 5, 1)) + np.arange(4)) % 20).reshape(n, 20); i1, i2 = blocos(20000), blocos(20000); ic = lambda v: np.percentile(v, [2.5, 97.5])

# médias por morador e séries anuais
tudo = Periodo(b, RB, mes, ano); serie = {}; L, M = [], []
for t in (25, 20):
    o, e = b.mede(RB, tudo, t, True); o, e = b.regioes(o), b.regioes(e); serie[t] = o
    for g, nome in enumerate(REGIOES):
        for y in range(56): L.append([t, nome, 1970 + y, *o[g, y].round(3), *e[g, y].round(3)])
        for q, m in enumerate(MEDIDAS): x, y = o[g, :20, q], o[g, 36:, q]; M.append([t, nome, m, x.mean(), y.mean(), y.mean() - x.mean(), *ic(y[i2].mean(1) - x[i1].mean(1))])
grava(pd.DataFrame(M, columns=['limiar_C', 'regiao', 'medida', 'media_1970_1989', 'media_2006_2025', 'mudanca', 'mudanca_ic95_inf', 'mudanca_ic95_sup']).round(4), SAI / 'medias_por_morador.csv')
grava(pd.DataFrame(L, columns=['limiar_C', 'regiao', 'ano', 'noites', 'maior_sequencia'] + [f'noites_em_{l}_ou_mais' for l in LS] + [f'esperado_{l}_ou_mais' for l in LS]), SAI / 'permutacao_series_anuais.csv')

# excesso sobre o acaso em cada período
X = []
for (fonte, t), (O, E) in R.items():
    for g, nome in enumerate(REGIOES):
        for q in range(1, 6):
            for p in (1, 2): o, e = O[(p, p, p)][g, q], E[(p, p)][g, q]; X.append([t, fonte, nome, MEDIDAS[q], '1970-1989' if p == 1 else ('2006-2025' if fonte == 'ERA5-Land' else '2006-2023'), round(o, 4), round(e, 4), round(o - e, 4), round(o / e, 2) if e >= .01 else np.nan])
grava(pd.DataFrame(X, columns=['limiar_C', 'ordem_dos_dias', 'regiao', 'medida', 'periodo', 'observado', 'esperado_ao_acaso', 'excesso', 'razao']), SAI / 'permutacao_excesso.csv')
grava(pd.DataFrame([[t, fonte, nome, MEDIDAS[q], *k, round(O[k][g, q], 4), round(E[k[1:]][g, q], 4)] for (fonte, t), (O, E) in R.items() for g, nome in enumerate(REGIOES) for q in range(1, 6) for k in CENARIOS],
      columns=['limiar_C', 'ordem_dos_dias', 'regiao', 'medida', 'periodo_da_ordem', 'periodo_da_distribuicao_entre_anos', 'periodo_da_frequencia', 'observado', 'esperado_ao_acaso']), SAI / 'decomposicao_cenarios.csv')

# contribuições e intervalos
rep = {}
for fonte, f in (('ERA5-Land', 'nacional_ordem_era5land.npz'), ('BR-DWGD', 'nacional_ordem_br_dwgd.npz')):
    q = np.load(REP / f); O, E = q['O'].astype('f8'), q['E'].astype('f8'); Z = {k: O[:, j, :, 1:] - E[:, 2 * (k[1] - 1) + k[2] - 1] for j, k in enumerate(CENARIOS)}; rep[fonte] = (Z[(2, 2, 2)] - Z[(1, 1, 1)], *shapley(Z))      # mudança, O, A, F: réplica x região x medida
anual20 = [(lambda o, e: b.regioes(o)[:, :, 2:] - b.regioes(e))(*b.mede(p.X, p, 20, True)) for p in pe.values()]; D = []
for (fonte, t), (O, E) in R.items():
    Z = {k: O[k] - E[k[1:]] for k in CENARIOS}; c = shapley(Z); mud = Z[(2, 2, 2)] - Z[(1, 1, 1)]; f2 = ((Z[(1, 1, 2)] - Z[(1, 1, 1)]) + (Z[(2, 2, 2)] - Z[(2, 2, 1)])) / 2
    for g, nome in enumerate(REGIOES):
        for q in range(1, 6):
            v = [mud[g, q], c[2, g, q], c[1, g, q], c[0, g, q]]; lim = [(np.nan, np.nan)] * 4
            if t == 25: lim = [ic(rep[fonte][j][1:, g, q - 1]) for j in (0, 3, 2, 1)]
            elif q > 1: lim[0] = ic(anual20[1][g, :, q - 2][i2].mean(1) - anual20[0][g, :, q - 2][i1].mean(1))
            D.append([t, fonte, nome, MEDIDAS[q], Z[(1, 1, 1)][g, q], Z[(2, 2, 2)][g, q], *sum([[a, *l] for a, l in zip(v, lim)], []), v[1] / v[0] * 100 if abs(v[0]) >= .01 else np.nan, mud[g, q] - f2[g, q], len(rep[fonte][0]) - 1 if t == 25 else np.nan])
col = sum([[k, k + '_ic95_inf', k + '_ic95_sup'] for k in ('mudanca', 'frequencia', 'distribuicao_entre_anos', 'ordem_dos_dias')], [])
D = pd.DataFrame(D, columns=['limiar_C', 'fonte_da_ordem', 'regiao', 'medida', 'excesso_1970_1989', 'excesso_periodo_recente', *col, 'parte_da_frequencia_pct', 'ordem_em_um_passo', 'replicas']); D['replicas'] = D.replicas.astype('Int64')
grava(D.round({**{k: 4 for k in D.columns[4:-1]}, 'parte_da_frequencia_pct': 1}), SAI / 'decomposicao_tres_fatores.csv')

# as mesmas temperaturas nas duas ordens dos dias, 2006-2023
T = []
par = {o: periodo(ate23, o) for o in ('era', 'br')}
for t in (25, 20):
    a, c = [med(b.compoe(p, p, p, meses_da_ordem(p, p)), p, t) for p in par.values()]
    for g, nome in enumerate(REGIOES):
        for q, m in enumerate(MEDIDAS): T.append([t, nome, m, round(a[g, q], 3), round(c[g, q], 3), round((c[g, q] / a[g, q] - 1) * 100, 1) if a[g, q] >= .01 else np.nan])
grava(pd.DataFrame(T, columns=['limiar_C', 'regiao', 'medida', 'ordem_era5land', 'ordem_br_dwgd', 'diferenca_pct']), SAI / 'ordem_dos_dias_media_nacional.csv')
