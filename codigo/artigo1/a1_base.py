"""Base do artigo 1: a referência diária do país com as quatro linhas corrigidas de Manaus.

Uso: python a1_base.py PASTA PASTA_MANAUS PASTA_ARTIGO

Lê    PASTA         RB.npy, cel_br.npz e br_mean.npy (BR-DWGD, usado só pela ordem dos dias)
      PASTA_MANAUS  RB.npy e pesos.npz, de ../1b_manaus.py
Grava PASTA_ARTIGO  RB.npy, br_mean.npy e cel_br.npz. A linha de Manaus passa a ser a das células sem registro próprio, e as
                    células da A101, do SBEG e do SBMN viram três linhas no fim, cada uma com os seus moradores"""
import numpy as np, sys, pathlib

ENT, MAN, SAI = map(pathlib.Path, sys.argv[1:4]); SAI.mkdir(parents=True, exist_ok=True)
z = np.load(ENT / 'cel_br.npz'); p = np.load(MAN / 'pesos.npz'); im = int(p['im']); proprias = p['locais']; fr = p['W'][:3]; n = len(z['MU'])
RB, BR, M = np.load(ENT / 'RB.npy', mmap_mode='r'), np.load(ENT / 'br_mean.npy', mmap_mode='r'), np.load(MAN / 'RB.npy'); im_src = int(z['src'][im]); assert (z['src'] == im_src).sum() == 1
R = np.concatenate([np.asarray(RB), M[1:4]]).astype(RB.dtype); R[im_src] = M[4]; np.save(SAI / 'RB.npy', R); np.save(SAI / 'br_mean.npy', np.concatenate([np.asarray(BR), np.repeat(np.asarray(BR[im_src])[None], 3, 0)]))
fica = np.ones(len(z['ci']), bool); fica[proprias] = False; k = np.flatnonzero(fica); ci = np.r_[z['ci'][k], np.arange(n, n + 3)].astype(z['ci'].dtype); wp = np.r_[z['wp'][k], np.ones(3)].astype('f8'); j = ci == im; wp[j] /= wp[j].sum()
pop = np.r_[z['PT'], z['PT'][im] * fr]; pop[im] = z['PT'][im] * (1 - fr.sum()); mais = lambda a: np.r_[a, [a[im]] * 3]
np.savez(SAI / 'cel_br.npz', ci=ci, wp=wp.astype(z['wp'].dtype), DEL=np.vstack([z['DEL'][k], np.zeros((3, 12), z['DEL'].dtype)]), PT=pop, MU=mais(z['MU']), UF=mais(z['UF']), NOME=mais(z['NOME']), src=np.r_[z['src'], RB.shape[0] + np.arange(3)].astype(z['src'].dtype))
print('base com', n + 3, 'linhas municipais e', R.shape[0], 'séries; moradores de Manaus por linha:', np.r_[fr, 1 - fr.sum()].round(3))
