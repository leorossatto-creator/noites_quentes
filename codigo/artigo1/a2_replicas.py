"""Réplicas da decomposição nacional a 25 °C, com tudo refeito em cada uma.

Uso: python a2_replicas.py PASTA_ARTIGO ORDEM REPLICAS SEMENTE THREADS SAIDA.npz
     ORDEM: era (ERA5-Land, até 2025) ou br (BR-DWGD, até 2023)

Cada réplica sorteia os anos de cada período em blocos de quatro anos seguidos e refaz as distribuições mensais, as trocas, os oito
cenários e as quatro bases embaralhadas. As células de cada município entram em classes de 0,2 °C, e o dia 29 de fevereiro sai.
A linha 0 da saída é o período sem sorteio.

Grava O [réplica, cenário (ordem, entre anos, frequência), região, medida] e E [réplica, base (entre anos, frequência), região,
      medida sem o total]: o valor observado e o esperado ao acaso, médias dos anos. As listas estão em nucleo.py.
As réplicas usadas no artigo estão em dados/artigo1/replicas: era com 400 e a semente 20261225; br com 300 (20261225) e 700 (77)."""
import sys, os
os.environ['OMP_NUM_THREADS'] = sys.argv[5]
import numpy as np, time
from nucleo import *

b = Base(sys.argv[1], .2); ordem, NR, semente, saida, t, B = sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), sys.argv[6], 25, 4
RB = np.nan_to_num(np.load(b.pasta / 'RB.npy')); ano, mes, dia = calendario(RB.shape[1]); ok = ~((mes == 1) & (dia == 28)); s1, s2 = (ano < 20) & ok, (ano >= 36) & (ano < (56 if ordem == 'era' else 54)) & ok
# municípios que nunca chegam a 25 °C ficam fora da conta
mn = np.array([b.TH[t][b.cst[m]:b.cst[m + 1]].min() if b.cst[m + 1] > b.cst[m] else 99. for m in range(b.n)]); mx = np.maximum(RB[:, s1].max(1), RB[:, s2].max(1)); vivo = mx[b.src] >= mn - .01; lin = np.unique(b.src[vivo]); pos = np.zeros(len(RB), int); pos[lin] = np.arange(len(lin))
k = np.repeat(vivo, np.diff(b.cst)); b.TH = {t: np.ascontiguousarray(b.TH[t][k])}; b.wp = np.ascontiguousarray(b.wp[k]); b.cst = np.r_[0, np.cumsum(np.diff(b.cst) * vivo)].astype('i8'); b.src = pos[b.src].astype('i4'); RB = RB[lin]
BR = np.load(b.pasta / 'br_mean.npy', mmap_mode='r') if ordem == 'br' else None
faz = lambda s: Periodo(b, RB[:, s], mes[s], ano[s], None if BR is None else np.nan_to_num(np.asarray(BR[lin][:, np.flatnonzero(s)]), nan=0.))
P1, P2 = faz(s1), faz(s2); print(vivo.sum(), 'municípios,', len(b.wp), 'classes de células', flush=True)


class Sorteado:
    def __init__(r, p, anos):
        r.nd, r.S0, r.sm, r.sy, r.ns, r.ny, r.off, r.X = p.nd, p.S0, p.sm, p.sy, p.ns, p.ny, p.off, p.X; r.SV, r.SR, r.W = np.empty_like(p.SV), np.empty_like(p.SR), np.empty_like(p.W); anos = anos.astype('i4')
        b.lib.reamostra(P(p.SV), P(p.SR), P(p.W), len(p.X), p.nd, P(p.S0), P(p.sm), p.ns, P(p.off), P(anos), int(p.ny), P(r.SV), P(r.SR), P(r.W))


r = np.random.default_rng(semente); anos = lambda n: np.concatenate([(r.integers(0, n) + np.arange(B)) % n for _ in range(-(-n // B))])[:n]; meses = lambda a, o: ((a.sy % o.ny) * 12 + a.sm).astype('i4')
O, E, t0 = np.zeros((NR + 1, 8, 9, 6), 'f4'), np.zeros((NR + 1, 4, 9, 5), 'f4'), time.time()
for i in range(NR + 1):
    y = (np.arange(P1.ny), np.arange(P2.ny)) if i == 0 else (anos(P1.ny), anos(P2.ny)); p = {1: Sorteado(P1, y[0]), 2: Sorteado(P2, y[1])}
    for j, (o, a, f) in enumerate(CENARIOS):
        Y = b.compoe(p[o], p[a], p[f], meses(p[a], p[o]))
        if o != a: O[i, j] = b.regioes(b.mede(Y, p[a], t)).mean(1); continue
        x, e = b.mede(Y, p[a], t, True); O[i, j] = b.regioes(x).mean(1); n = 12 if i == 0 else 1
        maior = np.mean([b.regioes(b.mede(b.embaralha(Y, p[a], 7 * i + 1000 * (q + 1)), p[a], t))[:, :, 1].mean(1) for q in range(n)], 0); E[i, 2 * (a - 1) + f - 1] = np.c_[maior, b.regioes(e).mean(1)]
    if i % 50 == 0: print(i, round(time.time() - t0), 's', flush=True); np.savez_compressed(saida, O=O[:i + 1], E=E[:i + 1])
np.savez_compressed(saida, O=O, E=E); print('FIM')
