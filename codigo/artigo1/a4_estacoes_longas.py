"""Decomposição em três fatores nas estações com registro longo, a 25 °C.

Uso: python a4_estacoes_longas.py PASTA PASTA_REPLICAS PASTA_SAIDA              tabelas
     python a4_estacoes_longas.py PASTA replicas N SEMENTE com_maior|sem_maior SAIDA.npy

Entram as estações com oito ou mais anos completos (350 dias) em 1970-89 e em 2006-25. A diferença mensal entre estação e referência é
varrida à procura da data com a maior estatística t, com 24 meses ou mais de cada lado, e a mudança da média nessa data é o degrau. A
estimativa principal usa as estações com degrau menor que 1,0 °C.

Réplicas: blocos de quatro anos e caixas de 5° de estações, com tudo refeito. No artigo, 400 com a maior sequência (semente 31) e 2.000
sem ela (semente 202). Saída: [réplica, (excesso antes, excesso depois, O, A, F), medida], com o ponto na linha 0.
Grava estacoes_longas.csv, decomposicao_estacoes.csv, decomposicao_estacoes_classes.csv, decomposicao_estacoes_por_degrau.csv e
      decomposicao_estacoes_ordem_dos_vizinhos.csv"""
import sys
from nucleo_estacoes import *

d = Dados(sys.argv[1]); ano, mes = d.ano, d.mes; longas = np.flatnonzero((d.completo[:, :20].sum(1) >= 8) & (d.completo[:, 36:].sum(1) >= 8) & d.terra); PAREAMENTOS = (0, 3, 7, 11, 16)


def degrau(x):                                      # série mensal -> t, posição e tamanho da maior mudança de média
    n = len(x); m = (0, None, None)
    for i in range(24, n - 24):
        a, b = x[:i], x[i:]; s = np.sqrt(((a - a.mean()) ** 2).sum() + ((b - b.mean()) ** 2).sum()) / np.sqrt(n - 2); t = abs(a.mean() - b.mean()) / (s * np.sqrt(1 / i + 1 / (n - i)))
        if t > m[0]: m = (t, i, b.mean() - a.mean())
    return m


ref = d.referencia(longas); DG = []
for i, p in zip(longas, ref):
    g = pd.Series(d.obs[i] - p).groupby(ano * 12 + mes).agg(['mean', 'count']); x = g['mean'].where(g['count'] >= 20); x = (x - x.groupby(x.index % 12).transform('mean')).dropna(); t, k, tam = degrau(x.values); DG.append((round(t, 1), f'{1970 + x.index[k] // 12}-{x.index[k] % 12 + 1:02d}', tam, len(x)))
tam = np.abs([x[2] for x in DG]); boas = longas[tam < 1]


class Decomposicao:
    """Anos de 365 dias, iguais nos dois períodos, para que o sorteio de anos valha em todas as séries."""

    def __init__(s, ix):
        ok = ~((mes == 1) & (d.dia == 28)); d1, d2 = np.flatnonzero((ano < 20) & ok), np.flatnonzero((ano >= 36) & ok); s.B = {1: d.obs[ix][:, d1], 2: d.obs[ix][:, d2]}; s.V = {1: d.completo[ix][:, :20], 2: d.completo[ix][:, 36:]}
        s.sl, s.mes, s.ano = (ano[d1] * 12 + mes[d1]).astype('i8'), mes[d1], ano[d1]; s.ini = np.flatnonzero(np.r_[True, np.diff(s.sl) != 0]); s.cx = caixas(d.la[ix], d.lo[ix])

    def uma(s, y1, y2, salto, maior):
        anos = {1: y1, 2: y2}; B = {p: np.ascontiguousarray(s.B[p][:, (anos[p][:, None] * 365 + np.arange(365)).ravel()]) for p in (1, 2)}; V = {p: s.V[p][:, anos[p]] for p in (1, 2)}; ok = {p: np.add.reduceat(np.isfinite(B[p]), s.ini, 1) >= 23 for p in (1, 2)}; O, E = {}, {}
        conta = (lambda X: metr(X, s.sl, s.ano, 20, 25., LS)[0][1:]) if maior else (lambda X: metr_o(X, s.ano, 20, 25., LS)); junta = lambda M, p: np.stack([media_valida(x, V[p]) for x in M], 1)
        for a, f in product((1, 2), (1, 2)):
            X = compoe(B[a], B[a], B[f], s.sl, s.mes, 240, -1, ok[a]) if a != f else B[a]; O[(a, a, f)] = junta(conta(X), a); e = junta(metr_e(X, s.sl, s.ano, 20, 25., LS, PRT, 240), a)
            if maior: e = np.c_[media_valida(metr(emb_(X, s.sl, int(y1.sum() * 31 + y2.sum() + a * 7 + f)), s.sl, s.ano, 20, 25., LS)[0][1], V[a]), e]
            E[(a, f)] = e; o = 3 - a; O[(o, a, f)] = junta(conta(compoe(B[o], B[a], B[f], s.sl, s.mes, 240, salto, ok[o])), a)
        Z = {k: O[k] - E[k[1:]] for k in CENARIOS}; return np.stack([Z[(1, 1, 1)], Z[(2, 2, 2)], *shapley(Z)])

    def ponto(s, maior=False): i = np.arange(20); return np.mean([s.uma(i, i, q, maior) for q in PAREAMENTOS], 0)      # por estação

    def replicas(s, n, semente, maior):
        r = np.random.default_rng(semente); nc = s.cx.max() + 1; anos = lambda: np.concatenate([(r.integers(0, 20) + np.arange(4)) % 20 for _ in range(5)]); L = [np.nanmean(s.ponto(maior), 1)]
        for _ in range(n):
            x = s.uma(anos(), anos(), int(r.integers(0, 20)), maior); w = np.bincount(r.integers(0, nc, nc), minlength=nc)[s.cx].astype(float); g = np.isfinite(x).all((0, 2)); L.append(np.einsum('kim,i->km', np.nan_to_num(x), w * g) / (w * g).sum())
        return np.array(L)


if sys.argv[2] == 'replicas':
    np.save(sys.argv[6], Decomposicao(boas).replicas(int(sys.argv[3]), int(sys.argv[4]), sys.argv[5] == 'com_maior')); sys.exit()

REP, SAI = pathlib.Path(sys.argv[2]), pathlib.Path(sys.argv[3]); SAI.mkdir(parents=True, exist_ok=True); X = Decomposicao(longas).ponto(); e = d.est.iloc[longas]; DUR = MEDIDAS[2:]
T = pd.DataFrame(dict(estacao=e.est.values, nome=e.nome.values, uf=e.uf.values, lat=d.la[longas], lon=d.lo[longas], anos_1970_1989=d.completo[longas, :20].sum(1), anos_2006_2025=d.completo[longas, 36:].sum(1), degrau_C=np.round([x[2] for x in DG], 2), data_do_degrau=[x[1] for x in DG], meses_comparados=[x[3] for x in DG], na_estimativa_principal=np.where(tam < 1, 'sim', 'não')))
for q, l in enumerate(LS):
    for j, n in enumerate(('excesso_1970_1989', 'excesso_2006_2025', 'ordem_dos_dias', 'distribuicao_entre_anos', 'frequencia')): T[f'{n}_{l}_ou_mais'] = X[j, :, q].round(3)
grava(T, SAI / 'estacoes_longas.csv')

S = []
for nome, k in (('todas as longas', tam < 99), ('sem a de Manaus (82331)', e.est.values != '82331'), *((f'degrau abaixo de {v:g} °C'.replace('.', ','), tam < v) for v in (1.5, 1., .75, .5))):
    x = np.nanmean(X[:, k], 1); m = x[1] - x[0]; S += [[nome, int(k.sum()), DUR[q], *np.round([x[0, q], x[1, q], m[q], x[4, q], x[3, q], x[2, q]], 4), round(x[4, q] / m[q] * 100, 1)] for q in range(4)]
grava(pd.DataFrame(S, columns=['estacoes', 'n', 'medida', 'excesso_1970_1989', 'excesso_2006_2025', 'mudanca', 'frequencia', 'distribuicao_entre_anos', 'ordem_dos_dias', 'parte_da_frequencia_pct']), SAI / 'decomposicao_estacoes_por_degrau.csv')

A, B = np.load(REP / 'estacoes_72_com_maior_sequencia.npy').astype('f8'), np.load(REP / 'estacoes_72.npy').astype('f8'); B = np.concatenate([A[:, :, 1:], B[1:]]); ic = lambda v: np.percentile(v[1:], [2.5, 97.5]); L = []; O = B[:, 2]; dp = O[1:].std(0); c = np.percentile(np.abs((O[1:] - O[1:].mean(0)) / dp).max(1), 95)
for q in range(5):
    R = A[:, :, 0] if q == 0 else B[:, :, q - 1]; m = R[:, 1] - R[:, 0]; sim = [np.nan] * 2 if q == 0 else [O[0, q - 1] - c * dp[q - 1], O[0, q - 1] + c * dp[q - 1]]
    L.append([MEDIDAS[q + 1], len(boas), *np.round([R[0, 0], R[0, 1], *sum([[v[0], *ic(v)] for v in (m, R[:, 4], R[:, 3], R[:, 2])], []), *sim], 4), round(R[0, 4] / m[0] * 100, 1), len(R) - 1])
col = sum([[k, k + '_ic95_inf', k + '_ic95_sup'] for k in ('mudanca', 'frequencia', 'distribuicao_entre_anos', 'ordem_dos_dias')], [])
grava(pd.DataFrame(L, columns=['medida', 'estacoes', 'excesso_1970_1989', 'excesso_2006_2025', *col, 'ordem_dos_dias_simultaneo_inf', 'ordem_dos_dias_simultaneo_sup', 'parte_da_frequencia_pct', 'replicas']), SAI / 'decomposicao_estacoes.csv')
classes = lambda V: np.stack([V[:, 0] - V[:, 1], V[:, 1] - V[:, 2], V[:, 2] - V[:, 3], V[:, 3]], 1); OC, MC = classes(O), classes(B[:, 1] - B[:, 0])
grava(pd.DataFrame([[n, *np.round([MC[0, q], *ic(MC[:, q]), OC[0, q], *ic(OC[:, q])], 4)] for q, n in enumerate(('5 a 6', '7 a 9', '10 a 13', '14 ou mais'))], columns=['duracao_da_sequencia', *col[:3], *col[9:]]), SAI / 'decomposicao_estacoes_classes.csv')

# as mesmas temperaturas na ordem dos dias dos vizinhos, sem a própria estação
D = distancia(d.la[:, None], d.lo[:, None], d.la[None], d.lo[None]); s1, s2 = ano < 20, ano >= 36; sl = (ano[s1] * 12 + mes[s1]).astype('i8'); Y = {1: np.ascontiguousarray(d.obs[boas][:, s1]), 2: np.ascontiguousarray(d.obs[boas][:, s2])}; F = {}
for nome, km, kmax in (('vizinhas além de 5 km', 5., 8), ('vizinhas além de 50 km', 50., 8), ('vizinhas além de 200 km', 200., 8), ('vizinha mais próxima', 5.1, 1)): F[nome] = {p: np.ascontiguousarray(interp_fora(d.anomalias(s, d.usa), D, km, kmax, int(s.sum()))[0][boas]) for p, s in ((1, s1), (2, s2))}
for nome, arq in (('BR-DWGD', 'br_mean.npy'), ('ERA5-Land', 'era_mean.npy')): G = d.grade(arq, d.est.m.values[boas]); F[nome] = {1: np.ascontiguousarray(G[:, s1]), 2: np.ascontiguousarray(G[:, s2])}
comum = {p: np.where(np.all([np.isfinite(F[k][p]) for k in F if k != 'vizinhas além de 5 km'], 0), Y[p], np.nan) for p in (1, 2)}; V = {p: np.stack([np.isfinite(comum[p][:, sl // 12 == y]).sum(1) >= 350 for y in range(20)], 1) for p in (1, 2)}; g = np.flatnonzero((V[1].sum(1) >= 6) & (V[2].sum(1) >= 6)); L = []
for nome in ('própria estação', *F):
    B = {p: np.ascontiguousarray((comum[p] if nome == 'própria estação' else poe(comum[p], F[nome][p], sl, 240))[g]) for p in (1, 2)}; ok = {p: np.stack([np.isfinite(B[p][:, sl == s]).mean(1) >= .8 for s in range(240)], 1) for p in (1, 2)}; O, E = {}, {}; junta = lambda M, p: np.stack([media_valida(x, V[p][g]) for x in M], 1)
    for a, f in product((1, 2), (1, 2)):
        X = compoe(B[a], B[a], B[f], sl, mes[s1], 240, -1, ok[a]) if a != f else B[a]; x, e = metr(X, sl, sl // 12, 20, 25., LS); O[(a, a, f)] = junta(x[2:], a); E[(a, f)] = junta(e, a); o = 3 - a; O[(o, a, f)] = np.mean([junta(metr(compoe(B[o], B[a], B[f], sl, mes[s1], 240, q, ok[o]), sl, sl // 12, 20, 25., LS)[0][2:], a) for q in PAREAMENTOS], 0)
    Z = {k: O[k] - E[k[1:]] for k in CENARIOS}; c = shapley({k: np.nan_to_num(v) for k, v in Z.items()}).mean(1); m = (Z[(2, 2, 2)] - Z[(1, 1, 1)]).mean(0); L += [[nome, len(g), DUR[q], *np.round([m[q], c[2, q], c[1, q], c[0, q]], 4)] for q in range(4)]
grava(pd.DataFrame(L, columns=['ordem_dos_dias_de', 'estacoes', 'medida', 'mudanca', 'frequencia', 'distribuicao_entre_anos', 'ordem_dos_dias']), SAI / 'decomposicao_estacoes_ordem_dos_vizinhos.csv')
