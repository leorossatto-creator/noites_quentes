"""Referência diária de 1970 a 2025: ERA5-Land ajustado, por quantis, ao nível do BR-DWGD.

Uso: python 1_referencia.py PASTA_ENTRADA PASTA_SAIDA

Lê    era_mean.npy  [município, dia]  mínima diária do ERA5-Land, °C, 1970-01-01 a 2025-12-31
      br_mean.npy   [município, dia]  mínima diária do BR-DWGD, °C, 1970-01-01 a 2024-03-20
      cel_br.npz    linha da série de cada município (campo src)
      projbr_in.npz células, moradores e coordenadas usadas pelo programa 2
Grava RB.npy                          referência diária, °C, nas mesmas linhas de era_mean.npy
      projbr_in.npz                   as entradas do programa 2 com os quantis da referência: QF25 (1996-2025) e QP25 (1970-94),
                                      [mês, município, 200 quantis]

Em cada mês, com os dias de 2009 a 20/03/2024 do próprio mês e dos dois vizinhos, cada faixa da mínima
do ERA5-Land recebe a diferença entre os quantis das duas bases. O ajuste vale para toda a série.
Os 24 dias sem dado de 2024 e 2025 (sem_dado, em comum.py) ficam fora dos quantis do ajuste e dos quantis da referência, e
recebem na referência a média dos dois dias vizinhos."""
import numpy as np, sys, pathlib
from numba import njit, prange
from comum import sem_dado, preenche

ENT, SAI = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2])
dia = np.datetime64('1970-01-01') + np.arange(20454)
ano = dia.astype('datetime64[Y]').astype(int) + 1970
mes = dia.astype('datetime64[M]').astype(int) % 12 + 1
falta = sem_dado(dia)
TQ = (np.arange(100) + .5) / 100          # quantis do ajuste
TAU = (np.arange(200) + .5) / 200         # quantis guardados para a correção dos modelos


@njit(parallel=True)
def aplica(X, QE, DQ, out):
    for i in prange(X.shape[0]):
        out[i] = X[i] + np.interp(X[i], QE[i], DQ[i])


era, br = np.load(ENT / 'era_mean.npy', mmap_mode='r'), np.load(ENT / 'br_mean.npy', mmap_mode='r')
nd = br.shape[1]; recente = (dia[:nd] >= np.datetime64('2009-01-01')) & ~falta[:nd]
R = np.empty(era.shape, 'f4')
for k in range(1, 13):
    w = np.flatnonzero(recente & np.isin(mes[:nd], [(k - 2) % 12 + 1, k, k % 12 + 1]))
    qe, qb = [np.quantile(np.asarray(b[:, w]), TQ, axis=1, method='hazen').T for b in (era, br)]
    cols = np.flatnonzero(mes == k); X = np.asarray(era[:, cols]); o = np.empty_like(X)
    crescente = np.maximum.accumulate(qe + np.arange(100) * 1e-5, 1)      # desempata quantis iguais do ERA5-Land
    aplica(X.astype('f8'), crescente.astype('f8'), (qb - qe).astype('f8'), o); R[:, cols] = o
np.save(SAI / 'RB.npy', preenche(R, falta))

src = np.load(ENT / 'cel_br.npz')['src']
quantis = lambda a, b: np.stack([np.quantile(R[:, (ano >= a) & (ano <= b) & (mes == k) & ~falta], TAU, axis=1, method='hazen').T for k in range(1, 13)]).astype('f4')[:, src]
np.savez(SAI / 'projbr_in.npz', **{**np.load(ENT / 'projbr_in.npz'), 'QF25': quantis(1996, 2025), 'QP25': quantis(1970, 1994)})
print('referência gravada', R.shape, 'dias sem dado:', falta.sum())
