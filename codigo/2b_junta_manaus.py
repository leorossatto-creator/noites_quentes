"""Leva Manaus corrigida para as saídas nacionais.

Uso: python 2b_junta_manaus.py PASTA PASTA_MANAUS PASTA_FINAL

Lê    as saídas de 2_noites_quentes.py nas duas pastas e pesos.npz
Grava PASTA_FINAL  as mesmas saídas nacionais com a coluna de Manaus trocada pela média das quatro linhas corrigidas, pesada
                   pelos moradores, e as células do município com os valores próprios; manaus_estacoes.npz, a referência
                   corrigida no lugar de cada estação do INMET em Manaus; e as entradas que os programas 3 e 4 leem"""
import numpy as np, pandas as pd, sys, pathlib, shutil
from comum import MODELOS

ENT, MAN, SAI = map(pathlib.Path, sys.argv[1:4]); SAI.mkdir(parents=True, exist_ok=True)
p = np.load(MAN / 'pesos.npz'); W, im, cel = p['W'], int(p['im']), p['cel']
com = np.flatnonzero(np.load(ENT / 'cel_br.npz')['wp'] > 0); onde = np.searchsorted(com, cel); tem = com[np.minimum(onde, len(com) - 1)] == cel
cm = np.load(MAN / 'cel_br.npz'); linha = {}                                 # célula nacional -> linha das saídas de Manaus
hb = np.flatnonzero(cm['wp'] > 0); pos = {int(h): i for i, h in enumerate(hb)}; n = len(cel)
for i, c in enumerate(p['locais']): linha[int(c)] = pos[n + i]
for i, r in enumerate(p['resto']):
    if n + 3 + i in pos: linha[int(cel[r])] = pos[n + 3 + i]
alvo = np.array([a for a, c, t in zip(onde, cel, tem) if t]); fonte = np.array([linha[int(c)] for c, t in zip(cel, tem) if t])


def troca(v, m, eixo):                             # confere a linha 0 (sem correção) e põe a média das linhas corrigidas
    v, m = np.moveaxis(v, eixo, -1), np.moveaxis(m, eixo, -1); assert np.nanmax(np.abs(v[..., im] - m[..., 0])) < .15      # por arredondamento, um dia no limite do limiar pode cair do outro lado em uma célula, e a do SBMN tem 9% dos moradores
    v[..., im] = (m[..., 1:].astype('f8') * W).sum(-1); return np.moveaxis(v, -1, eixo)


for nome in ['obs', *MODELOS]:
    a, b = dict(np.load(ENT / f'v21_{nome}.npz')), np.load(MAN / f'v21_{nome}.npz')
    for k in a:
        if k in ('OF', 'hb', 'SP'): continue
        if k in ('cel20', 'cel25'): a[k][alvo] = b[k][fonte]
        elif k == 'CL': a[k][..., alvo] = b[k][..., fonte]
        else: a[k] = troca(a[k], b[k], {'S': 2, 'A1': 3, 'A2': 3}.get(k, 0 if nome == 'obs' else -1))
    np.savez(SAI / f'v21_{nome}.npz', **a)
for f in ('cel_br.npz', 'RB.npy', 'br_mean.npy', 'SS.pkl', 'est_br.npz'):
    if not (SAI / f).exists(): (SAI / f).symlink_to((ENT / f).resolve())
est = pd.read_pickle(ENT / 'SS.pkl').reset_index(drop=True); R = np.load(MAN / 'RB.npy'); DEL = np.load(ENT / 'cel_br.npz')['DEL']; mes = (np.datetime64('1970-01-01') + np.arange(R.shape[1])).astype('datetime64[M]').astype(int) % 12
k = np.flatnonzero(est.m.values == im); loc = [int(c) for c in p['locais']]
painel = np.stack([R[1 + loc.index(c)] if c in loc else R[4] + DEL[c][mes].astype('f4') for c in est.cel.values[k].astype(int)])
np.savez(SAI / 'manaus_estacoes.npz', estacao=k, painel=painel)
print('Manaus trocada em', 1 + len(MODELOS), 'arquivos;', len(alvo), 'células; estações do município:', est.est.values[k].tolist())
