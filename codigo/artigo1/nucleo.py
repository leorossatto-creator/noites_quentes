"""Base nacional do artigo 1: leitura, trocas entre períodos e contagens. Usado pelos programas a2, a3 e a6.

A base (a1_base.py) tem uma linha por município e quatro para Manaus: as células da A101, do SBEG e do SBMN e as demais.
Medidas, nesta ordem: noites por ano, maior sequência do ano e noites em sequências de 5, 7, 10 e 14 ou mais.
Regiões, nesta ordem: as de REGIOES. Toda média é por morador, com a população de 2022."""
import numpy as np, ctypes as ct, pathlib, subprocess
from itertools import permutations, product

AQUI = pathlib.Path(__file__).parent; LS = (5, 7, 10, 14); MANAUS, SEM_DADO = 1302603, 2605459
MEDIDAS = ['noites por ano', 'maior sequência', '5 ou mais', '7 ou mais', '10 ou mais', '14 ou mais']
REGIOES = ['Brasil', 'Norte', 'Nordeste', 'Centro-Oeste', 'Sudeste', 'Sul', 'Brasil sem Manaus', 'Norte sem Manaus', 'Manaus']
UF_REGIAO = dict(zip('RO AC AM RR PA AP TO MA PI CE RN PB PE AL SE BA MG ES RJ SP PR SC RS MS MT GO DF'.split(), [1] * 7 + [2] * 9 + [4] * 4 + [5] * 3 + [3] * 4))
CENARIOS = [(o, a, f) for o in (1, 2) for a in (1, 2) for f in (1, 2)]      # período de onde vem a ordem, a distribuição entre os anos e a frequência
P = lambda a: a.ctypes.data_as(ct.c_void_p)


def biblioteca():
    so = AQUI / 'tresf.so'
    if not so.exists(): subprocess.run(['g++', '-O3', '-march=native', '-ffast-math', '-fopenmp', '-shared', '-fPIC', str(AQUI / 'tresf.cpp'), '-o', str(so)], check=True)
    return ct.CDLL(str(so))


def calendario(nd):
    d = np.datetime64('1970-01-01') + np.arange(nd); m = d.astype('datetime64[M]'); return d.astype('datetime64[Y]').astype(int), m.astype(int) % 12, (d - m).astype(int)     # anos desde 1970, mês, dia


class Base:
    """agrupa: junta as células de cada município em classes de 0,2 °C de desvio médio (usado só nas réplicas)."""

    def __init__(s, pasta, agrupa=0.):
        s.pasta = pathlib.Path(pasta); s.lib = biblioteca(); z = np.load(s.pasta / 'cel_br.npz'); h = np.flatnonzero(z['wp'] > 0)
        s.ci, s.wp, s.DEL = z['ci'][h], np.ascontiguousarray(z['wp'][h]).astype('f8'), z['DEL'][h].astype('f8'); s.src = z['src'].astype('i4'); s.n = len(s.src); s.cod, s.uf, s.nome = z['MU'].astype(int), z['UF'], z['NOME']
        if agrupa:
            k = s.ci * 100000 + np.floor(s.DEL.mean(1) / agrupa).astype('i8') + 5000; u, i = np.unique(k, return_inverse=True); w = np.bincount(i, s.wp)
            s.DEL = np.stack([np.bincount(i, s.wp * s.DEL[:, m]) / w for m in range(12)], 1); s.ci = (u // 100000).astype('i8'); s.wp = np.ascontiguousarray(w)
        assert (np.diff(s.ci) >= 0).all(); s.cst = np.r_[0, np.cumsum(np.bincount(s.ci, minlength=s.n))].astype('i8'); s.TH = {t: np.ascontiguousarray(t - s.DEL, dtype='f4') for t in (20, 25)}
        s.pop = z['PT'].astype('f8').copy(); s.pop[s.cod == SEM_DADO] = 0; rg = np.array([UF_REGIAO[u] for u in s.uf]); fora = s.cod != MANAUS
        s.W = np.stack([s.pop] + [s.pop * (rg == r) for r in range(1, 6)] + [s.pop * fora, s.pop * (rg == 1) * fora, s.pop * ~fora]); s.W /= s.W.sum(1, keepdims=True)

    def regioes(s, a): return np.einsum('rm,myk->ryk', s.W, a)                 # município x ano x medida -> região x ano x medida

    def mede(s, X, p, t, esperado=False):
        X = np.ascontiguousarray(X, dtype='f4'); o = np.zeros((s.n, p.ny, 6)); e = np.zeros((s.n, p.ny, 4)) if esperado else None
        s.lib.mede(P(X), p.nd, P(s.src), s.n, P(s.cst), P(s.TH[t]), P(s.wp), P(p.S0), P(p.sm), P(p.sy), p.ns, int(p.ny), int(esperado), P(o), P(e) if esperado else None); return (o, e) if esperado else o

    def compoe(s, o, a, f, meses):
        Y = np.empty_like(a.X); s.lib.compoe(P(f.SV), P(f.off), f.nd, P(a.SR), P(a.S0), P(a.sm), a.ns, P(a.off), a.nd, P(o.W), P(o.S0), o.nd, P(meses), len(a.X), P(Y)); return Y

    def embaralha(s, X, p, semente):
        Y = np.empty_like(X); s.lib.embaralha(P(X), len(X), p.nd, P(p.S0), p.ns, ct.c_uint64(semente), P(Y)); return Y


class Periodo:
    """Série municipal de um período e seus três componentes. ordem: outra série, que empresta só a ordem dos dias dentro do mês."""

    def __init__(s, base, X, mes, ano, ordem=None):
        s.X = np.ascontiguousarray(X, dtype='f4'); s.nd = X.shape[1]; k = np.r_[np.flatnonzero(np.r_[True, np.diff(ano * 12 + mes) != 0]), len(mes)].astype('i4'); s.S0 = k; s.sm = mes[k[:-1]].astype('i4')
        s.sy = (ano[k[:-1]] - ano[0]).astype('i4'); s.ns = len(s.sm); s.ny = s.sy.max() + 1; s.off = np.r_[0, np.cumsum(np.bincount(mes, minlength=12))].astype('i4')
        s.SV, s.SR, s.W = np.empty_like(s.X), np.empty(s.X.shape, 'i2'), np.empty(s.X.shape, 'u1'); base.lib.prep(P(s.X), len(s.X), s.nd, P(s.S0), P(s.sm), s.ns, P(s.off), P(s.SV), P(s.SR), P(s.W))
        if ordem is not None: s.W = Periodo(base, ordem, mes, ano).W


def meses_da_ordem(a, o, salto=0):
    """mês de o que empresta a ordem a cada mês de a: mesmo mês civil, ano correspondente, deslocado em múltiplos de quatro para casar os bissextos"""
    y = a.sy + salto; y = y % 20 if o.ny == 20 else y; y = np.where(y >= o.ny, y - 4 * np.ceil((y - o.ny + 1) / 4).astype(int), y); m = (y * 12 + a.sm).astype('i4'); assert (np.diff(o.S0)[m] >= np.diff(a.S0)).all(); return m


def shapley(E):
    """E[(o, a, f)] -> contribuições de O, A e F: média das seis ordens de substituição"""
    c = np.zeros((3,) + E[(1, 1, 1)].shape)
    for p in permutations(range(3)):
        k = [1, 1, 1]
        for i in p: antes = E[tuple(k)]; k[i] = 2; c[i] += (E[tuple(k)] - antes) / 6
    return c


def grava(df, arquivo): df.to_csv(arquivo, index=False, sep=';', decimal=',', encoding='utf-8-sig'); print(pathlib.Path(arquivo).name, len(df), 'linhas', flush=True)
