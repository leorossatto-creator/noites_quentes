"""Validação regional da margem típica: a margem prevista contra o erro medido em estações que ficaram fora da curva.

Uso: python 5_validacao.py PASTA PASTA_SAIDA

Lê    confianca.npz (valor de cada estação e do painel no lugar dela, 2009-25) e SS.pkl
Grava brasil_validacao_da_confianca.csv

O país é dividido em blocos de 5° por 5°. As estações de cada bloco recebem a margem de uma curva calculada só com os outros
blocos. A razão é o erro médio medido dividido pela margem média prevista: acima de 1, a margem é pequena para a região. O
intervalo de 95% vem de 6.000 sorteios de blocos inteiros. A referência em grade é a mesma nos dois lados, e o teste avalia a
margem, sem avaliar a exposição média da população."""
import numpy as np, pandas as pd, sys, pathlib

ENT, SAI = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2])
c = np.load(ENT / 'confianca.npz'); est = pd.read_pickle(ENT / 'SS.pkl').reset_index(drop=True)
fonte = (pathlib.Path(__file__).parent / '3_confianca.py').read_text(encoding='utf-8'); exec(fonte[fonte.index('def curva('):fonte.index('def nivel(')])   # a mesma curva do programa 3
R = {u: r for r, v in {'Norte': 'AC AP AM PA RO RR TO', 'Nordeste': 'AL BA CE MA PB PE PI RN SE', 'Centro-Oeste': 'DF GO MT MS', 'Sudeste': 'ES MG RJ SP', 'Sul': 'PR RS SC'}.items() for u in v.split()}
reg = np.array([R[u] for u in est.uf]); la, lo = est.lat.values.astype(float), est.lon.values.astype(float); bloco = np.array([f'{int(np.floor(a / 5))}_{int(np.floor(b / 5))}' for a, b in zip(la, lo)])
r = np.random.default_rng(5); L = []
for j, medida in enumerate(('noites_20C', 'noites_25C', 'maior_sequencia_20C', 'maior_sequencia_25C')):
    o, p, s = c['EST'][j], c['PAN'][j], c['SENS'][j]; e = np.abs(p - o); k = c['USA'] & np.isfinite(o); m = np.full(len(o), np.nan)
    for b in np.unique(bloco[k]): f = k & (bloco != b); i = k & (bloco == b); m[i] = np.interp(s[i], *curva(s[f], e[f]))
    for nome in ('Brasil', 'Norte', 'Nordeste', 'Centro-Oeste', 'Sudeste', 'Sul'):
        q = k & ((reg == nome) | (nome == 'Brasil')); B = np.unique(bloco[q]); x, y = [np.array([v[q & (bloco == b)].sum() for b in B]) for v in (e, m)]; ix = r.integers(0, len(B), (6000, len(B))); a, z = np.percentile(x[ix].sum(1) / y[ix].sum(1), [2.5, 97.5])
        L.append([medida, nome, int(q.sum()), e[q].mean().round(2), m[q].mean().round(2), (e[q].mean() / m[q].mean()).round(2), round(a, 2), round(z, 2)])
pd.DataFrame(L, columns=['medida', 'regiao', 'estacoes', 'erro_medio_medido', 'margem_media_prevista', 'razao', 'razao_ic95_inferior', 'razao_ic95_superior']).to_csv(SAI / 'brasil_validacao_da_confianca.csv', index=False, sep=';', decimal=',', encoding='utf-8-sig')
print('validação gravada;', len(np.unique(bloco[c['USA']])), 'blocos')
