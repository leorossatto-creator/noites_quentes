"""Constantes e leituras usadas pelos programas 3 e 4."""
import numpy as np, pathlib

MODELOS = ['GFDL-ESM4', 'MPI-ESM1-2-HR', 'MRI-ESM2-0', 'MIROC6', 'ACCESS-ESM1-5', 'CNRM-ESM2-1',
           'GISS-E2-1-G', 'CMCC-ESM2', 'NorESM2-LM', 'BCC-CSM2-MR', 'FGOALS-g3', 'ACCESS-CM2']
CENARIOS = ['SSP1-2.6', 'SSP2-4.5', 'SSP3-7.0', 'SSP5-8.5']
JANELAS = [2020, 2025, 2030, 2035, 2040, 2045, 2050]          # ano central de cada janela de 20 anos
ALVOS = JANELAS[2:]
LIMIARES = (20, 25)
P1, P2 = slice(0, 20), slice(36, 56)                           # 1970-89 e 2006-25 nas séries anuais 1970-2025
COMBINACOES = [(s, a) for s in range(4) for a in range(5)]     # cenário x ano-alvo, na ordem das tabelas
NIVEIS = ['muito baixa', 'baixa', 'média', 'alta', 'muito alta']
SEM_DADO = 2605459                                             # Fernando de Noronha: a grade não cobre a ilha

mediana_faixa = lambda a: np.quantile(a, [.5, .1, .9], 0)      # mediana, 10% e 90% entre os modelos


class Resultados:
    """Saídas de 2_noites_quentes.py. Índice 0 = 20 °C, 1 = 25 °C.

    M1 usa a ordem dos dias do modelo (20 anos) e M2 a ordem observada em 1996-2025 (30 anos aquecidos).
    Medidas: 0 noites por ano, 1 noites em sequências de 10 ou mais, 2 maior sequência do ano,
             3 parte dos anos com 10 ou mais seguidas, 4 parte dos anos com ao menos uma noite."""

    def __init__(self, pasta):
        p = self.pasta = pathlib.Path(pasta)
        c = np.load(p / 'cel_br.npz')
        self.cod, self.nome, self.uf, self.ref = c['MU'], c['NOME'], c['UF'], c['src']
        self.valido = self.cod != SEM_DADO
        com = np.flatnonzero(c['wp'] > 0)                      # células com moradores
        self.ci, self.hab = c['ci'][com], c['hab'][com]        # município de cada célula; 1% ou mais dos moradores
        self.obs = dict(np.load(p / 'v21_obs.npz'))
        z = [np.load(p / f'v21_{m}.npz') for m in MODELOS]
        self.M1 = np.stack([x['M1'] for x in z]).astype('f8')  # [modelo, limiar, medida, cenário, janela, município]
        self.M2 = np.stack([x['M2'] for x in z]).astype('f8')
        self.sp = np.stack([x['SP'] for x in z]).astype('f8')  # [modelo, limiar, (total, chance), cenário, 2016-2050, 645]
        self.celulas = np.median(np.stack([x['CL'] for x in z]), 0)            # [limiar, cenário, alvo, célula]
        self.teste = {k: np.median(np.stack([x[k] for x in z]), 0) for k in z[0].files if k[:2] in ('ra', 'id', 'f1', 'f2', 'p1', 'p2')}

    def faixa_interna(self, v):
        """menor e maior valor entre as células com 1% ou mais dos moradores; v [..., célula]"""
        k = np.flatnonzero(self.hab); m = self.ci[k]; i = np.flatnonzero(np.r_[True, m[1:] != m[:-1]])
        lo = np.full(v.shape[:-1] + (len(self.cod),), np.nan); hi = lo.copy()
        lo[..., m[i]] = np.minimum.reduceat(v[..., k], i, axis=-1); hi[..., m[i]] = np.maximum.reduceat(v[..., k], i, axis=-1)
        return lo, hi
