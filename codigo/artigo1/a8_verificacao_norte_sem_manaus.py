"""Verificação do bootstrap no Norte sem Manaus, a 25 °C.

Uso: python a8_verificacao_norte_sem_manaus.py PASTA_ARTIGO REPLICAS_22 REPLICAS_23 PASTA_SAIDA

Lê    PASTA_ARTIGO   a base de a1_base.py
      REPLICAS_22    dados/artigo1/replicas da versão 2.2 (git show v2.2:dados/artigo1/replicas/ARQUIVO)
      REPLICAS_23    dados/artigo1/replicas, com verificacao_dados_22_ordem_era5land.npz: as 400 réplicas de a2_replicas.py refeitas
                     com os dados da versão 2.2
Grava verificacao_bootstrap_norte_sem_manaus.csv

A base ao acaso das sequências de 5, 7, 10 e 14 noites ou mais é exata. A da maior sequência vem de séries embaralhadas, e por isso o
intervalo dela pode depender do embaralhamento. O programa faz três comparações com os mesmos sorteios de anos:
1. Versão 2.2 e versão 2.3, como publicadas.
2. Dados da 2.2 com os embaralhamentos da 2.3. Na ordem do ERA5-Land, as réplicas foram refeitas. Na do BR-DWGD, troca-se só a base ao
   acaso da maior sequência, porque a parte observada é a mesma nas duas versões.
3. Dados da 2.3 com outros quatro embaralhamentos, refeitos aqui só com os municípios do Norte sem Manaus. As medidas de base exata servem
   de conferência: saem iguais às de a2_replicas.py."""
import sys, numpy as np, pandas as pd
from nucleo import *

b = Base(sys.argv[1], .2); R22, R23, SAI = map(pathlib.Path, sys.argv[2:5]); SAI.mkdir(parents=True, exist_ok=True); NSM, t, B, OUTROS = REGIOES.index('Norte sem Manaus'), 25, 4, 4
RB = np.nan_to_num(np.load(b.pasta / 'RB.npy')); ano, mes, dia = calendario(RB.shape[1]); ok = ~((mes == 1) & (dia == 28)); BR_ = np.load(b.pasta / 'br_mean.npy', mmap_mode='r')
vivo = b.W[NSM] > 0; lin = np.unique(b.src[vivo]); pos = np.zeros(len(RB), int); pos[lin] = np.arange(len(lin)); k = np.repeat(vivo, np.diff(b.cst))
b.TH = {t: np.ascontiguousarray(b.TH[t][k])}; b.wp = np.ascontiguousarray(b.wp[k]); b.cst = np.r_[0, np.cumsum(np.diff(b.cst) * vivo)].astype('i8'); b.src = pos[b.src].astype('i4'); RB = RB[lin]; print(int(vivo.sum()), 'municípios,', len(b.wp), 'classes de células', flush=True)
media = lambda x: b.regioes(x)[NSM].mean(0)


class Sorteado:
    def __init__(r, p, anos):
        r.nd, r.S0, r.sm, r.sy, r.ns, r.ny, r.off, r.X = p.nd, p.S0, p.sm, p.sy, p.ns, p.ny, p.off, p.X; r.SV, r.SR, r.W = np.empty_like(p.SV), np.empty_like(p.SR), np.empty_like(p.W); anos = anos.astype('i4')
        b.lib.reamostra(P(p.SV), P(p.SR), P(p.W), len(p.X), p.nd, P(p.S0), P(p.sm), p.ns, P(p.off), P(anos), int(p.ny), P(r.SV), P(r.SR), P(r.W))


def refaz(ordem, NR, semente):                      # como a2_replicas.py, com a maior sequência em OUTROS embaralhamentos
    s1, s2 = (ano < 20) & ok, (ano >= 36) & (ano < (56 if ordem == 'era' else 54)) & ok; faz = lambda s: Periodo(b, RB[:, s], mes[s], ano[s], None if ordem == 'era' else np.nan_to_num(np.asarray(BR_[lin][:, np.flatnonzero(s)]), nan=0.)); P1, P2 = faz(s1), faz(s2)
    r = np.random.default_rng(semente); anos = lambda n: np.concatenate([(r.integers(0, n) + np.arange(B)) % n for _ in range(-(-n // B))])[:n]; meses = lambda a, o: ((a.sy % o.ny) * 12 + a.sm).astype('i4')
    O, E = np.zeros((NR + 1, 8, 6)), np.zeros((OUTROS, NR + 1, 4, 5))
    for i in range(NR + 1):
        y = (np.arange(P1.ny), np.arange(P2.ny)) if i == 0 else (anos(P1.ny), anos(P2.ny)); p = {1: Sorteado(P1, y[0]), 2: Sorteado(P2, y[1])}
        for j, (o, a, f) in enumerate(CENARIOS):
            Y = b.compoe(p[o], p[a], p[f], meses(p[a], p[o]))
            if o != a: O[i, j] = media(b.mede(Y, p[a], t)); continue
            x, e = b.mede(Y, p[a], t, True); O[i, j] = media(x); E[:, i, 2 * (a - 1) + f - 1, 1:] = media(e)
            for c in range(OUTROS): E[c, i, 2 * (a - 1) + f - 1, 0] = np.mean([media(b.mede(b.embaralha(Y, p[a], 7 * i + 1000 * (q + 1) + 1000003 * (c + 1)), p[a], t))[1] for q in range(12 if i == 0 else 1)])
    return O, E


def partes(O, E): Z = {k: O[:, j, 1:] - E[:, 2 * (k[1] - 1) + k[2] - 1] for j, k in enumerate(CENARIOS)}; m = Z[(2, 2, 2)] - Z[(1, 1, 1)]; return m, shapley(Z)[2]
def le(arq): q = np.load(arq); return q['O'][:, :, NSM].astype('f8'), q['E'][:, :, NSM].astype('f8')


L = []
def anota(ordem, conjunto, O, E, medidas=range(5)):
    m, f = partes(O, E)
    for q in medidas: a, z = np.percentile(m[1:, q], [2.5, 97.5]); c, d = np.percentile(f[1:, q], [2.5, 97.5]); L.append([ordem, MEDIDAS[q + 1], conjunto, len(m) - 1, *np.round([a, z, z - a, c, d], 3)])


for ordem, arq, lotes in (('ERA5-Land', 'nacional_ordem_era5land.npz', [('era', 400, 20261225)]), ('BR-DWGD', 'nacional_ordem_br_dwgd.npz', [('br', 300, 20261225), ('br', 700, 77)])):
    O22, E22 = le(R22 / arq); O23, E23 = le(R23 / arq); anota(ordem, 'versão 2.2', O22, E22)
    if ordem == 'ERA5-Land': anota(ordem, 'dados da 2.2, embaralhamentos da 2.3', *le(R23 / 'verificacao_dados_22_ordem_era5land.npz'))
    else: H = E22.copy(); H[:, :, 0] = E23[:, :, 0]; anota(ordem, 'dados da 2.2, embaralhamentos da 2.3', O22, H)
    anota(ordem, 'versão 2.3', O23, E23); X = [refaz(*l) for l in lotes]; O = np.concatenate([x[0] if i == 0 else x[0][1:] for i, x in enumerate(X)]); E = np.concatenate([x[1] if i == 0 else x[1][:, 1:] for i, x in enumerate(X)], 1)
    print(ordem, 'maior diferença para a2_replicas.py: observado', np.abs(O - O23).max().round(5), 'base exata', np.abs(E[0, :, :, 1:] - E23[:, :, 1:]).max().round(5), flush=True)
    for c in range(OUTROS): anota(ordem, f'versão 2.3, outro embaralhamento ({c + 1})', O, E[c], [0])
grava(pd.DataFrame(L, columns=['ordem_dos_dias', 'medida', 'conjunto', 'replicas', 'mudanca_ic95_inf', 'mudanca_ic95_sup', 'largura_do_intervalo', 'frequencia_ic95_inf', 'frequencia_ic95_sup']), SAI / 'verificacao_bootstrap_norte_sem_manaus.csv')
