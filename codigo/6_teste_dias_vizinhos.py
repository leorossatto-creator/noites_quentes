"""Teste da média dos dias vizinhos em fins de mês com dado.

Uso: python 6_teste_dias_vizinhos.py PASTA PASTA_SAIDA

Lê    RB.npy e cel_br.npz
Grava teste_dias_vizinhos.csv

Nos 24 dias sem dado de 2024 e 2025, a referência recebe a média dos dois dias vizinhos (comum.py). Aqui a mesma troca é feita
no último dia de todos os meses de 1970 a 2023, que têm dado, e as contagens são refeitas. São 12 dias trocados por ano, como em
2024 e 2025. As linhas de temperatura dão o erro da troca nos próprios dias. Médias do país pesadas pelos moradores."""
import numpy as np, pandas as pd, sys, pathlib, importlib
from comum import preenche

ENT, SAI = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2]); p2 = importlib.import_module('2_noites_quentes')
z = np.load(ENT / 'cel_br.npz'); hb = np.flatnonzero(z['wp'] > 0); ci, wp, DEL = z['ci'][hb], z['wp'][hb], z['DEL'][hb].astype('f8'); n = len(z['src']); cst = np.r_[0, np.cumsum(np.bincount(ci, minlength=n))]
pop = np.where(z['MU'].astype(int) == 2605459, 0, z['PT']); pop = pop / pop.sum(); dia = np.datetime64('1970-01-01') + np.arange(19723)       # até 31/12/2023
ano, mes = dia.astype('datetime64[Y]').astype(int), dia.astype('datetime64[M]').astype(int) % 12; NA = 54
fim = np.r_[mes[1:] != mes[:-1], False]                                     # 31/12/2023 fica como está: o dia seguinte é de outro ano da conta
R = np.asarray(np.load(ENT / 'RB.npy', mmap_mode='r')[z['src']][:, :len(dia)]); T = preenche(R.copy(), fim); PER = {'1970-1989': slice(0, 20), '2006-2023': slice(36, 54)}; L = []


def conta(X, t):
    _, N, S, N10 = p2.conta(X, np.arange(n), mes, ano, NA, cst, t - DEL, p2.dias(mes, ano), p2.MD, True); return [(pop[ci] * wp) @ v for v in (N, N10, S)]


for t in (20, 25):
    a, b = conta(R, t), conta(T, t)
    for m, x, y in zip(('noites por ano', 'noites em sequências de 10 ou mais', 'maior sequência do ano'), a, b):
        for nome, s in PER.items(): d = (y - x)[s]; L.append([f'{m}, {t} °C', nome, *np.round([x[s].mean(), y[s].mean(), d.mean(), d.min(), d.max()], 3)])
for nome, s in PER.items():
    k = np.flatnonzero(fim & (ano >= s.start) & (ano < s.stop)); d = np.nan_to_num(T[:, k] - R[:, k]); x = pop @ np.nan_to_num(R[:, k]); L.append(['mínima do último dia do mês, °C', nome, *np.round([x.mean(), x.mean() + (pop @ d).mean(), (pop @ d).mean(), (pop @ d).min(), (pop @ d).max()], 3)])
    L.append(['erro típico da troca (raiz do erro quadrático médio), °C', nome, np.nan, np.nan, np.round(np.sqrt((pop @ d ** 2).mean()), 3), np.nan, np.nan])
pd.DataFrame(L, columns=['medida', 'periodo', 'com_o_dado', 'com_a_media_dos_vizinhos', 'diferenca', 'menor_diferenca', 'maior_diferenca']).to_csv(SAI / 'teste_dias_vizinhos.csv', index=False, sep=';', decimal=',', encoding='utf-8-sig')
print('teste gravado;', int(fim.sum()), 'dias trocados')
