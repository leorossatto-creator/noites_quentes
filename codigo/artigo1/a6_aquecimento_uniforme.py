"""O mesmo aquecimento somado a todos os dias de 2006-2025, com a ordem dos dias mantida.

Uso: python a6_aquecimento_uniforme.py PASTA_ARTIGO PASTA_SAIDA

Grava aquecimento_uniforme_regioes.csv, de 0 a 2 °C em passos de 0,25 °C, e aquecimento_uniforme_municipios.csv, com 0 e 1 °C.
O período começa no seu primeiro dia, e as sequências iniciadas antes de 2006 entram cortadas."""
import numpy as np, pandas as pd, sys
from nucleo import *

b = Base(sys.argv[1]); SAI = pathlib.Path(sys.argv[2]); SAI.mkdir(parents=True, exist_ok=True); RB = np.nan_to_num(np.load(b.pasta / 'RB.npy')); ano, mes, _ = calendario(RB.shape[1]); s = ano >= 36
X = np.ascontiguousarray(RB[:, s], dtype='f4'); p = Periodo(b, X, mes[s], ano[s]); GRAUS = np.arange(0, 2.01, .25); QUAIS = [0, 1, 4]; L, G = [], {}
TH = dict(b.TH)
for d in GRAUS:
    for t in (25, 20):
        b.TH = {t: np.ascontiguousarray(t - d - b.DEL, dtype='f4')}; o = b.mede(X, p, t); r = b.regioes(o).mean(1)
        for g, nome in enumerate(REGIOES): L.append([d, t, nome, *r[g, QUAIS].round(3)])
        if d in (0., 1.): G[d, t] = o.mean(1)[:, QUAIS]
grava(pd.DataFrame(L, columns=['aquecimento_C', 'limiar_C', 'regiao', 'noites_por_ano', 'maior_sequencia', 'noites_em_10_ou_mais']), SAI / 'aquecimento_uniforme_regioes.csv')
# uma linha por município: em Manaus, a média das quatro linhas pesada pelos moradores
cod, i, j = np.unique(b.cod, return_index=True, return_inverse=True); w = np.where(b.pop > 0, b.pop, 1.); soma = np.bincount(j, w); T = pd.DataFrame(dict(cod_ibge=cod, municipio=b.nome[i], uf=b.uf[i]))
for t in (25, 20):
    for k, m in enumerate(('noites', 'maior_sequencia', 'noites_em_10_ou_mais')):
        for d, n in ((0., '2006_2025'), (1., 'mais_1C')): T[f'{m}_{t}C_{n}'] = (np.bincount(j, w * G[d, t][:, k]) / soma).round(2)
grava(T[T.cod_ibge != SEM_DADO], SAI / 'aquecimento_uniforme_municipios.csv')
