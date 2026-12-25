"""Auditoria da ordem dos dias e do nível da referência.

Uso: python a5_auditoria.py PASTA PASTA_ARTIGO1 PASTA_SAIDA

Lê    PASTA           SS.pkl, est_br.npz, cel_br.npz, projbr_in.npz, RB.npy, era_mean.npy, br_mean.npy, gsod.pkl e isd-history.csv
      PASTA_ARTIGO1   medias_por_morador.csv, de a3_permutacao_decomposicao.py
Grava auditoria_*.csv

Razões: as temperaturas de cada local são postas, dentro de cada mês, na ordem dos dias de outra fonte. As noites quentes do mês não mudam,
e a razão compara a duração resultante com a da ordem do próprio local, em 2006-2023. Entram só os dias em que todas as fontes têm dado.
Intervalos de 95%: sorteio de caixas de 5° de locais e de blocos de quatro anos.
A estação 82331, de Manaus, tem um degrau de nível e fica fora dos locais comparados e das vizinhas das estações. Ela segue entre as
vizinhas dos aeroportos, porque só a ordem dos dias dentro do mês é usada. Sem ela, as razões dos aeroportos mudam no máximo 0,02."""
import sys
from itertools import combinations
from scipy.special import ndtri
from nucleo_estacoes import *

d = Dados(sys.argv[1]); ano, mes, est = d.ano, d.mes, d.est; ART, SAI = pathlib.Path(sys.argv[2]), pathlib.Path(sys.argv[3]); SAI.mkdir(parents=True, exist_ok=True); nd = len(ano); reg = est.reg.values
DUR = MEDIDAS[1:]; ic = lambda v: np.nanpercentile(v[1:], [2.5, 97.5], 0); NOME_REG = dict(N='Norte', NE='Nordeste', CO='Centro-Oeste', SE='Sudeste', S='Sul')
VIZ = [('vizinhas além de 5 km', 5., 8), ('vizinhas além de 50 km', 50., 8), ('vizinhas além de 100 km', 100., 8), ('vizinhas além de 200 km', 200., 8), ('vizinha mais próxima', 5., 1)]


def duracoes(obs, F, a, b, usa, dias, anos=3):       # durações de cada local em cada ordem dos dias, no período [a, b)
    s = (ano >= a) & (ano < b); sl, y = ((ano[s] - a) * 12 + mes[s]).astype('i8'), ano[s] - a; falta = ~np.isfinite(obs[:, s])
    for k in F: falta |= ~np.isfinite(F[k])
    V = np.where(falta, np.nan, obs[:, s]); ok = np.stack([np.isfinite(V[:, y == j]).sum(1) >= dias for j in range(b - a)], 1); u = np.flatnonzero(usa & (ok.sum(1) >= anos)); V = np.ascontiguousarray(V[u])
    return dict(u=u, ok=ok[u], M={k: {t: metr(V if k == 'próprio local' else poe(V, np.ascontiguousarray(F[k][u]), sl, (b - a) * 12), sl, y, b - a, float(t), LS)[0] for t in (20, 25)} for k in ('próprio local', *F)})


def sorteia(D, la, lo, f, n, sub=None):              # f recebe o peso de cada local e ano
    r = np.random.default_rng(8); sub = np.arange(len(D['u'])) if sub is None else sub; ok = D['ok'][sub].astype(float); ny = ok.shape[1]; cx = caixas(la[D['u'][sub]], lo[D['u'][sub]]); nc = cx.max() + 1; L = []
    for i in range(n + 1):
        wc = np.ones(nc) if i == 0 else np.bincount(r.integers(0, nc, nc), minlength=nc); wy = np.ones(ny) if i == 0 else np.bincount(np.concatenate([(r.integers(0, ny) + np.arange(4)) % ny for _ in range(-(-ny // 4))])[:ny], minlength=ny)
        W = ok * wy; L.append(f(W / np.maximum(W.sum(1, keepdims=True), 1e-9) * (W.sum(1, keepdims=True) > 0) * wc[cx][:, None], sub))
    return np.array(L)


def razoes(D, la, lo, t, fontes, n=2000, sub=None):
    M = D['M']; soma = lambda k, q, W, s: (M[k][t][q][s] * W).sum()

    def f(W, s): e = [soma('próprio local', q, W, s) for q in range(1, 6)]; return [[soma(k, q, W, s) / e[q - 1] if e[q - 1] > 0 else np.nan for q in range(1, 6)] for k in fontes]
    return sorteia(D, la, lo, f, n, sub)


R = []
def anota(rede, conjunto, D, t, fontes, X, sub=None, contra='próprio local'):
    sub = np.arange(len(D['u'])) if sub is None else sub; ok = D['ok'][sub]; l, h = ic(X); base = [(D['M'][contra][t][q + 1][sub] * ok).sum(1).dot(1 / ok.sum(1)) / len(sub) for q in range(5)]
    for i, k in enumerate(fontes): R.extend([rede, conjunto, t, k, contra, DUR[q], len(sub), round(base[q], 3), *np.round([X[0, i, q], l[i, q], h[i, q]], 3)] for q in range(5))


# ---- estações do INMET
DIST = distancia(d.la[:, None], d.lo[:, None], d.la[None], d.lo[None]); grades = {k: d.grade(a, est.m.values) for k, a in (('ERA5-Land', 'era_mean.npy'), ('BR-DWGD', 'br_mean.npy'))}
def fontes_inmet(a, b): s = (ano >= a) & (ano < b); A = d.anomalias(s, d.usa); return {**{k: g[:, s] for k, g in grades.items()}, **{n: interp_fora(A, DIST, km, kmax, int(s.sum()))[0] for n, km, kmax in VIZ}}
F = fontes_inmet(36, 54); D = duracoes(d.obs, F, 36, 54, d.usa, 350); F70 = fontes_inmet(0, 20); D70 = duracoes(d.obs, F70, 0, 20, d.usa, 350); T = list(F); u = D['u']; RZ = {}
for t in (25, 20): RZ[t] = razoes(D, d.la, d.lo, t, T); anota('INMET', '2006-2023', D, t, T, RZ[t])
for r in ('N', 'NE', 'CO', 'SE', 'S'): s = np.flatnonzero(reg[u] == r); anota('INMET', f'2006-2023, {NOME_REG[r]}', D, 25, T, razoes(D, d.la, d.lo, 25, T, sub=s), s)
s = np.flatnonzero(np.isin(u, D70['u'])); anota('INMET', '2006-2023, estações com registro também em 1970-1989', D, 25, T, razoes(D, d.la, d.lo, 25, T, sub=s), s)

# se a razão das estações do Norte e do Nordeste valesse para todos os moradores dessas regiões
m = pd.read_csv(ART / 'medias_por_morador.csv', sep=';', decimal=',', encoding='utf-8-sig'); m = m[m.limiar_C == 25].set_index(['regiao', 'medida']).media_2006_2025; z = d.z; pop = np.where(z['MU'].astype(int) == 2605459, 0, z['PT']); wr = {r: pop[np.isin(z['UF'], u_.split())].sum() / pop.sum() for r, u_ in (('N', 'RO AC AM RR PA AP TO'), ('NE', 'MA PI CE RN PB PE AL SE BA'))}


def nacional(W, s):
    v = []
    for q in range(1, 6):
        x = m['Brasil', MEDIDAS[q]]
        for r in ('N', 'NE'): g = reg[u] == r; e = (D['M']['ERA5-Land'][25][q][g] * W[g]).sum(); x -= wr[r] * m[NOME_REG[r], MEDIDAS[q]] * (1 - (D['M']['próprio local'][25][q][g] * W[g]).sum() / e if e > 0 else np.nan)
        v.append(x)
    return v


X = sorteia(D, d.la, d.lo, nacional, 4000); l, h = ic(X); grava(pd.DataFrame([[25, n, round(m['Brasil', n], 3), *np.round([X[0, q], l[q], h[q]], 3)] for q, n in enumerate(DUR)], columns=['limiar_C', 'medida', 'media_nacional_2006_2025', 'com_a_razao_das_estacoes', 'ic95_inf', 'ic95_sup']), SAI / 'auditoria_sensibilidade_nacional.csv')

# ---- aeroportos: dias com 20 ou mais observações e mínima em grau inteiro derivada delas; anos com 300 ou mais dias
G = pd.read_pickle(d.pasta / 'gsod.pkl'); h = pd.read_csv(d.pasta / 'isd-history.csv', dtype=str); h['id'] = h.USAF + h.WBAN; num = lambda x: pd.to_numeric(x, errors='coerce').median()
AE = G.groupby('id').agg(lat=('LATITUDE', num), lon=('LONGITUDE', num), nome=('NAME', 'first')); AE['icao'] = h.drop_duplicates('id').set_index('id').ICAO.reindex(AE.index); AE = AE.reset_index(); la, lo = AE.lat.values, AE.lon.values
dia = (G.data.values.astype('datetime64[D]') - np.datetime64('1970-01-01')).astype(int); linha = G.id.map(dict(zip(AE.id, range(len(AE))))).values
def serie(n): X = np.full((len(AE), nd), np.nan); k = ((G.n >= n) & np.isfinite(G.c) & G.inteiro & (G.est == '*')).values & (dia < nd); X[linha[k], dia[k]] = np.round(G.c.values[k]); return X
ck = z['ck']; cl = ck[est.cel.values.astype(int)]; clat, clon = np.median(d.la + .1 * (cl // 391)) - .1 * (ck // 391), np.median(d.lo - .1 * (cl % 391)) + .1 * (ck % 391)      # centro das células de 0,1°
DC = np.array([np.where(z['wp'] > 0, distancia(a, o, clat, clon), 1e9) for a, o in zip(la, lo)]); ce = DC.argmin(1); AE['m'] = z['ci'][ce]; AE['uf'] = z['UF'][AE.m]; AE['municipio'] = z['NOME'][AE.m]; usa = (DC.min(1) < 15) & ~AE.icao.isin(['SBFN', 'SBLB']).values
DA = distancia(la[:, None], lo[:, None], d.la[None], d.lo[None]); s = (ano >= 36) & (ano < 54); A = d.anomalias(s, d.terra); ga = {k: d.grade(a, AE.m.values) for k, a in (('ERA5-Land', 'era_mean.npy'), ('BR-DWGD', 'br_mean.npy'))}
FA = {**{k: g[:, s] for k, g in ga.items()}, 'estações do INMET': interp_alvo(A, DA, 0., 8), 'estações do INMET além de 50 km': interp_alvo(A, DA, 50., 8), 'estações do INMET além de 200 km': interp_alvo(A, DA, 200., 8)}; TA = list(FA); A20 = serie(20)
DP = duracoes(A20, FA, 36, 54, usa, 300); ua = DP['u']; anota('aeroportos', '2006-2023', DP, 25, TA, razoes(DP, la, lo, 25, TA, 4000)); anota('aeroportos', '2006-2023', DP, 20, TA, razoes(DP, la, lo, 20, TA))
for n in (18, 24): Dn = duracoes(serie(n), FA, 36, 54, usa, 300); anota('aeroportos', f'2006-2023, dias com {n} ou mais observações', Dn, 25, TA, razoes(Dn, la, lo, 25, TA))
M = DP['M']; par = lambda W, i: [[(M['ERA5-Land'][25][q][i] * W).sum() / max((M['BR-DWGD'][25][q][i] * W).sum(), 1e-9) for q in range(1, 6)]]; anota('aeroportos', '2006-2023', DP, 25, ['ERA5-Land'], sorteia(DP, la, lo, par, 4000), contra='BR-DWGD')
W = DP['ok'] / DP['ok'].sum(1, keepdims=True); e10, r10 = [(M[k][25][4] * W).sum(1) for k in ('próprio local', 'ERA5-Land')]; ordem = np.argsort(-e10); sem3 = np.sort(ordem[3:]); anota('aeroportos', '2006-2023, sem ' + ', '.join(AE.icao.values[ua[ordem[:3]]]), DP, 25, TA, razoes(DP, la, lo, 25, TA, 6000, sem3), sem3)
grava(pd.DataFrame(R, columns=['rede', 'conjunto', 'limiar_C', 'ordem_dos_dias_de', 'comparada_com', 'medida', 'locais', 'duracao_media_na_ordem_de_comparacao', 'razao', 'razao_ic95_inf', 'razao_ic95_sup']), SAI / 'auditoria_razoes_de_duracao.csv')
I = [['10 ou mais', k, len(v), round(min(v), 3), round(max(v), 3)] for k in (1, 3) for v in [[(r10.sum() - r10[list(c)].sum()) / (e10.sum() - e10[list(c)].sum()) for c in combinations(range(len(ua)), k)]]]
grava(pd.DataFrame(I, columns=['medida', 'aeroportos_retirados', 'combinacoes', 'menor_razao', 'maior_razao']), SAI / 'auditoria_influencia_dos_aeroportos.csv')
TB = AE.iloc[ua][['icao', 'id', 'nome', 'lat', 'lon', 'municipio', 'uf']].rename(columns={'id': 'codigo_noaa'}); TB['anos_validos'] = DP['ok'].sum(1); TB['noites_25C_por_ano'] = media_valida(M['próprio local'][25][0], DP['ok']).round(1)
for k, n in (('próprio local', 'proprio'), ('ERA5-Land', 'era5land'), ('BR-DWGD', 'br_dwgd'), ('estações do INMET além de 50 km', 'inmet_50km')): TB[f'noites_em_10_ou_mais_{n}'] = media_valida(M[k][25][4], DP['ok']).round(2)
grava(TB, SAI / 'auditoria_aeroportos.csv')

# aeroporto e estação do INMET a menos de 15 km: mínimas iguais, viés e noites
L = []
for i in range(len(AE)):
    for j in np.argsort(np.where(d.terra, DA[i], 1e9))[:3]:
        g = np.isfinite(A20[i]) & np.isfinite(d.obs[j]) & (ano >= 36)
        if DA[i, j] > 15 or g.sum() <= 500: continue
        a, b = A20[i][g], d.obs[j][g]; L.append([AE.icao[i], est.est[j], est.nome[j], round(DA[i, j], 1), int(g.sum()), *np.round([np.mean(np.abs(a - b) < .05) * 100, np.mean(a - b), np.corrcoef(a, b)[0, 1], np.mean(a >= 25) * 365, np.mean(b >= 25) * 365], 2)])
grava(pd.DataFrame(L, columns=['icao', 'estacao', 'nome_da_estacao', 'distancia_km', 'dias_em_comum', 'minimas_iguais_pct', 'diferenca_media_C', 'correlacao', 'noites_25C_aeroporto', 'noites_25C_estacao']), SAI / 'auditoria_pares_aeroporto_estacao.csv')
# noites a 25 °C nos aeroportos comparados e na estação mais próxima, nos mesmos dias, com as duas mínimas em grau inteiro
L = []
for i in ua:
    j = np.where(d.terra, DA[i], 1e9).argmin(); g = np.isfinite(A20[i]) & np.isfinite(d.obs[j]) & (ano >= 39)
    if DA[i, j] < 15 and g.sum() > 700: a, b = [np.mean(x >= 25) * 365 for x in (A20[i][g], np.round(d.obs[j][g]))]; L.append([AE.icao[i], est.est[j], est.nome[j], round(DA[i, j], 1), int(g.sum()), round(a, 1), round(b, 1), round(abs(a - b), 1)])
grava(pd.DataFrame(L, columns=['icao', 'estacao', 'nome_da_estacao', 'distancia_km', 'dias_em_comum', 'noites_25C_aeroporto', 'noites_25C_estacao', 'diferenca_absoluta']), SAI / 'auditoria_noites_aeroporto_estacao.csv')

# ---- correlação entre um dia e o seguinte dentro do mês, nos municípios do Norte, 1970-1989
def corr1(X, k):                                     # em postos gaussianos por mês civil, sem a média de cada mês de cada ano
    W, m_, y = X[:, k], mes[k], ano[k]; Z = np.empty(W.shape, 'f4')
    for c in range(12): j = np.flatnonzero(m_ == c); Z[:, j] = ndtri((np.argsort(np.argsort(W[:, j], 1), 1) + .5) / len(j))
    i = np.flatnonzero(np.r_[True, np.diff(y * 12 + m_) != 0]); n = np.diff(np.r_[i, len(m_)]); Z -= np.repeat(np.add.reduceat(Z, i, 1) / n, n, 1); return (Z[:, 1:] * Z[:, :-1]).mean(1) / (Z ** 2).mean(1)


def corr1_estacao(x, k):
    x, m_, y = x[k], mes[k], ano[k]; Z = np.full(len(x), np.nan)
    for c in range(12): j = np.flatnonzero((m_ == c) & np.isfinite(x)); Z[j] = ndtri((np.argsort(np.argsort(x[j], kind='stable')) + .5) / len(j)) if len(j) > 30 else np.nan
    Z -= pd.Series(Z).groupby(y * 12 + m_).transform('mean').values; a, b = Z[:-1], Z[1:]; g = np.isfinite(a) & np.isfinite(b); return np.corrcoef(a[g], b[g])[0, 1]


k = ano < 20; q = np.load(d.pasta / 'projbr_in.npz'); no = np.flatnonzero(np.isin(z['UF'], 'RO AC AM RR PA AP TO'.split())); no = no[np.unique(z['src'][no], return_index=True)[1]]; boas = d.terra & (d.completo[:, :20].sum(1) >= 5); perto = distancia(q['latP'][no][:, None], q['lonP'][no][:, None], d.la[boas][None], d.lo[boas][None]).min(1)
C = {n: corr1(d.grade(a, no), k) for n, a in (('BR-DWGD', 'br_mean.npy'), ('ERA5-Land', 'era_mean.npy'))}; L = []
for a, b, n in ((0, 25, 'menos de 25'), (25, 75, '25 a 75'), (75, 150, '75 a 150'), (150, 1e9, 'mais de 150')):
    g = (perto >= a) & (perto < b) & np.isfinite(C['BR-DWGD']); L += [[f, n, int(g.sum()), round(v[g].mean(), 3), round(v[g].std(ddof=1) / np.sqrt(g.sum()), 4)] for f, v in C.items()]
v = np.array([corr1_estacao(d.obs[i], j) for j, c in ((k & (ano < 10), slice(0, 10)), (k & (ano >= 10), slice(10, 20))) for i in np.flatnonzero(d.terra & (reg == 'N') & (d.completo[:, c].sum(1) >= 3))]); L.append(['estações do INMET', 'no local', len(v), round(np.nanmean(v), 3), round(np.nanstd(v, ddof=1) / np.sqrt(np.isfinite(v).sum()), 4)])
grava(pd.DataFrame(L, columns=['fonte', 'distancia_a_estacao_km', 'n', 'correlacao_com_o_dia_seguinte', 'erro_padrao']), SAI / 'auditoria_correlacao_diaria_norte.csv')

# ---- diferença de nível entre a referência e as estações longas, por janela de anos
T = pd.read_csv(ART / 'estacoes_longas.csv', sep=';', decimal=',', encoding='utf-8-sig', dtype={'estacao': str}); i = np.array([np.flatnonzero((est.est == a) & (est.nome == b))[0] for a, b in zip(T.estacao, T.nome)]); L = []
for conj, ix in (('degrau abaixo de 1,0 °C', i[(T.na_estimativa_principal == 'sim').values]), ('todas as longas', i)):
    X = d.referencia(ix) - d.obs[ix]
    def linha(v, sem): b = v[np.random.default_rng(sem).integers(0, len(v), (4000, len(v)))].mean(1); return [len(v), *np.round([v.mean(), *np.percentile(b, [2.5, 97.5])], 3)]
    media = lambda k: (np.nanmean(X[:, k], 1), np.isfinite(X[:, k]).sum(1) >= 1000)
    for a, b in ((0, 10), (10, 20), (20, 30), (30, 36), (36, 46), (46, 56)): v, g = media((ano >= a) & (ano < b)); L.append([conj, f'{1970 + a}-{1969 + b}', *linha(v[g], 2)])
    (v1, g1), (v2, g2) = media(ano < 20), media((ano >= 36) & (ano < 54)); L.append([conj, 'mudança de 1970-1989 para 2006-2023', *linha((v2 - v1)[g1 & g2], 3)])
grava(pd.DataFrame(L, columns=['estacoes', 'periodo', 'n', 'referencia_menos_estacao_C', 'ic95_inf', 'ic95_sup']), SAI / 'auditoria_nivel_por_periodo.csv')
