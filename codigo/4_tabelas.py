"""Tabelas CSV do repositório.

Uso: python 4_tabelas.py PASTA PASTA_DADOS_ATUAL PASTA_SAIDA

Lê    saídas de 2_noites_quentes.py e confianca.npz
Grava as tabelas de noites, sequências e confiança. As colunas do aquecimento global (IPCC) são mantidas de
      PASTA_DADOS_ATUAL. A leitura direta do BR-DWGD usa a referência ajustada depois de 20/03/2024, quando essa base termina. Nas duas conferências com estações, os campos do painel são
      refeitos no lugar de cada estação."""
import numpy as np, pandas as pd, sys, pathlib, shutil
from comum import *

D = Resultados(sys.argv[1]); ATUAL, SAI = pathlib.Path(sys.argv[2]), pathlib.Path(sys.argv[3]); SAI.mkdir(parents=True, exist_ok=True)
CF = np.load(D.pasta / 'confianca.npz'); G = np.flatnonzero(D.valido); SP = np.flatnonzero(D.uf == 'SP'); ANOS = [str(a) for a in range(1970, 2026)]
FMT = dict(index=False, sep=';', decimal=',', encoding='utf-8-sig')
le = lambda f: pd.read_csv(ATUAL / f, sep=';', decimal=',', encoding='utf-8-sig')
junta = lambda f: np.concatenate([np.asarray(f(s, a), 'f8') for s, a in COMBINACOES])     # empilha cenário x ano-alvo
antes, hoje = lambda x: x[:, P1].mean(1), lambda x: x[:, P2].mean(1)
janela = lambda a: f'{ALVOS[a] - 9}-{ALVOS[a] + 10}'
num = lambda v, casas: [f'{x:.{casas}f}'.replace('.', ',') for x in v]
grava = lambda nome, linhas: (SAI / nome).write_text('\n'.join(linhas) + '\n', encoding='utf-8-sig')


def base(ix, uf=True):
    n = len(ix); d = dict(cod_ibge=np.tile(D.cod[ix], 20), municipio=np.tile(D.nome[ix], 20))
    if uf: d['uf'] = np.tile(D.uf[ix], 20)
    d['cenario'] = np.repeat([CENARIOS[s] for s, _ in COMBINACOES], n); d['ano_alvo'] = np.repeat([ALVOS[a] for _, a in COMBINACOES], n)
    return d


for i, t in enumerate(LIMIARES):
    casas = i + 1; ob = D.obs[f'ob{t}']; o0, o1 = antes(ob), hoje(ob); q = mediana_faixa(D.M1[:, i, 0]); lo, hi = D.faixa_interna(D.celulas[i]); med = q[0][:, 2:]; lo, hi = np.fmin(lo, med), np.fmax(hi, med)

    # total de noites, país
    d = base(G); d['media_de'] = np.repeat([janela(a) for _, a in COMBINACOES], len(G))
    for nome, f in dict(noites_mediana=lambda s, a: q[0][s, a + 2], p10_modelos=lambda s, a: q[1][s, a + 2], p90_modelos=lambda s, a: q[2][s, a + 2], parte_habitada_mais_fresca=lambda s, a: lo[s, a],
                        parte_habitada_mais_quente=lambda s, a: hi[s, a], observado_1970_1989=lambda s, a: o0, observado_2006_2025=lambda s, a: o1).items(): d[nome] = junta(lambda s, a: f(s, a)[G]).round(casas)
    d['modelos_com_aumento'] = junta(lambda s, a: (D.M1[:, i, 0, s, a + 2] > o1).sum(0)[G]).astype(int)
    if t == 25:
        c = mediana_faixa(D.M1[:, i, 4] * 100)
        for z, nome in enumerate(('chance_ao_menos_uma_pct', 'chance_p10_pct', 'chance_p90_pct')): d[nome] = junta(lambda s, a: c[z][s, a + 2][G]).round(0)
        d['chance_observada_2006_2025_pct'] = junta(lambda s, a: (D.obs['q25'][:, P2].mean(1) * 100)[G]).round(0)
    pd.DataFrame(d).to_csv(SAI / f'brasil_projecoes_{t}C.csv', **FMT)
    w = pd.DataFrame(ob[G].astype('f8').round(casas), columns=ANOS); w.insert(0, 'uf', D.uf[G]); w.insert(0, 'municipio', D.nome[G]); w.insert(0, 'cod_ibge', D.cod[G]); w.to_csv(SAI / f'brasil_observado_{t}C_1970_2025.csv', **FMT)

    # maior sequência, país: ordem observada dos dias (M2) e ordem dos modelos (M1)
    ml = D.obs[f'ml{t}']; s0, s1 = antes(ml), hoje(ml); c1 = (D.obs[f'p{t}'] * 100)[:, P2].mean(1)
    cab = ('cod_ibge;municipio;uf;cenario;ano_alvo;media_de;maior_sequencia_mediana;p10_modelos;p90_modelos;observado_1970_1989;observado_2006_2025;modelos_com_aumento;'
           'chance_10_seguidas_pct;chance_p10_pct;chance_p90_pct;chance_observada_2006_2025_pct;margem_tipica;confianca;metodo;cronologia_base;anos_cronologia')
    for M, x, nome in (('M2', '', f'brasil_sequencias_{t}C.csv'), ('M1', '1', f'brasil_sequencias_{t}C_ordem_dos_modelos.csv')):
        A = getattr(D, M); m, c = mediana_faixa(A[:, i, 2]), mediana_faixa(A[:, i, 3] * 100); K, MG, AC = CF['K' + x], CF['MG' + x], CF['AC' + x]; L = [cab]
        for g in G:
            for j, (s, a) in enumerate(COMBINACOES):
                fim = 'M2;observada 1996-2025;30' if M == 'M2' else f'M1;modelo {janela(a)};20'
                L.append(';'.join([str(D.cod[g]), D.nome[g], D.uf[g], CENARIOS[s], str(ALVOS[a]), janela(a), *num(m[:, s, a + 2, g], casas), *num([s0[g], s1[g]], casas), str(int(AC[2 + i, j, g])),
                                   *num(c[:, s, a + 2, g], 0), *num([c1[g]], 0), *num([MG[2 + i, 2 + j, g]], 1), NIVEIS[K[2 + i, 2 + j, g]], fim]))
        grava(nome, L)
    grava(f'brasil_sequencias_observado_{t}C_1970_2025.csv', ['cod_ibge;municipio;uf;' + ';'.join(ANOS)] + [';'.join([str(D.cod[g]), D.nome[g], D.uf[g], *num(ml[g], casas)]) for g in G])

# confiança: 2006-25 e 2050 nos quatro cenários
valor = [hoje(D.obs[k]) for k in ('ob20', 'ob25', 'ml20', 'ml25')]; K, MG = CF['K'], CF['MG']
L = ['cod_ibge;municipio;uf;medida;valor_2006_2025;margem_tipica_2006_2025;confianca_2006_2025;' + ';'.join(f'margem_2050_{c};confianca_2050_{c}' for c in CENARIOS) + ';mudanca_por_meio_grau;tem_estacao']
for g in G:
    for j, nome in enumerate(('noites_20C', 'noites_25C', 'maior_sequencia_20C', 'maior_sequencia_25C')):
        f = [y for s in range(4) for y in (*num([MG[j, 6 + 5 * s, g]], 1), NIVEIS[K[j, 6 + 5 * s, g]])]
        L.append(';'.join([str(D.cod[g]), D.nome[g], D.uf[g], nome, *num([valor[j][g], MG[j, 1, g]], 1), NIVEIS[K[j, 1, g]], *f, *num([CF['SN'][j, g]], 1), 'sim' if CF['com_estacao'][g] else 'não']))
grava('brasil_confianca.csv', L)

# painel de São Paulo: leitura direta do BR-DWGD, sem ajuste, nas mesmas células
RB = np.load(D.pasta / 'RB.npy', mmap_mode='r'); BR = np.load(D.pasta / 'br_mean.npy', mmap_mode='r'); CEL = np.load(D.pasta / 'cel_br.npz'); DEL, MORA = CEL['DEL'], CEL['wp']
dia = np.datetime64('1970-01-01') + np.arange(RB.shape[1]); ano = dia.astype('datetime64[Y]').astype(int); mes = dia.astype('datetime64[M]').astype(int) % 12


def direto(t):
    X = np.asarray(RB[D.ref[SP]]).copy(); B = np.asarray(BR[D.ref[SP]]); X[:, :B.shape[1]] = np.where(np.isfinite(B), B, X[:, :B.shape[1]])
    k = np.flatnonzero((MORA > 0) & np.isin(CEL['ci'], SP)); m = np.searchsorted(SP, CEL['ci'][k]); o = np.zeros((len(SP), 56))
    for y in range(56):
        q = np.flatnonzero(ano == y); n = np.concatenate([(X[m[a:a + 4000]][:, q] + DEL[k[a:a + 4000]][:, mes[q]].astype('f4') >= np.float32(t)).sum(1) for a in range(0, len(k), 4000)]); o[:, y] = np.bincount(m, n * MORA[k], len(SP))
    return o


# painel de São Paulo: 645 municípios, com os anos-alvo tirados das 35 janelas anuais
for i, t in enumerate(LIMIARES):
    casas = i + 1; suf = '' if t == 20 else '_25C'; ob = D.obs[f'ob{t}']; o0, o1 = antes(ob)[SP], hoje(ob)[SP]; W = D.sp[:, i, 0][:, :, [a - 2016 for a in ALVOS]]; q = mediana_faixa(W)
    lo, hi = D.faixa_interna(D.celulas[i]); med = mediana_faixa(D.M1[:, i, 0])[0][:, 2:]; lo, hi = np.fmin(lo, med)[..., SP], np.fmax(hi, med)[..., SP]
    d = base(SP, False); d['media_de'] = np.repeat([janela(a) for _, a in COMBINACOES], len(SP))
    for nome, f in dict(noites_mediana=lambda s, a: q[0][s, a], p10_modelos=lambda s, a: q[1][s, a], p90_modelos=lambda s, a: q[2][s, a], parte_habitada_mais_fresca=lambda s, a: lo[s, a], parte_habitada_mais_quente=lambda s, a: hi[s, a],
                        observado_1970_1989=lambda s, a: o0, observado_2006_2025=lambda s, a: o1).items(): d[nome] = junta(f).round(casas)
    if t == 20: d['aumento_desde_2006_2025'] = junta(lambda s, a: q[0][s, a] - o1).round(1)
    else: d['chance_ao_menos_uma_pct'] = junta(lambda s, a: np.quantile(D.sp[:, i, 1, s, ALVOS[a] - 2016] * 100, .5, axis=0)).round(2)
    d['modelos_com_aumento'] = junta(lambda s, a: (W[:, s, a] > o1).sum(0)).astype(int); d = pd.DataFrame(d); nome = f'projecoes_por_municipio{suf}.csv'
    for c in le(nome).columns:
        if c not in d: d[c] = le(nome)[c].values                                          # aquecimento global (IPCC AR6)
    d.to_csv(SAI / nome, **FMT)
    if t == 20:
        d = pd.DataFrame(base(SP, False))
        for z, m in enumerate(MODELOS): d[m] = junta(lambda s, a: W[z, s, a]).round(1)
        d.to_csv(SAI / 'projecoes_por_modelo.csv', **FMT)
    lo, hi = D.faixa_interna(D.obs[f'cel{t}'].T.astype('f8')); y = ob[SP]; r = lambda x: np.asarray(x, 'f8').ravel().round(casas); nome = f'observado_1970_2025_ponderado{suf}.csv'
    d = pd.DataFrame(dict(cod_ibge=np.repeat(D.cod[SP], 56), municipio=np.repeat(D.nome[SP], 56), ano=np.tile(np.arange(1970, 2026), len(SP)), noites=r(y), parte_habitada_mais_fresca=r(np.fmin(lo, ob.T).T[SP]), parte_habitada_mais_quente=r(np.fmax(hi, ob.T).T[SP])))
    if t == 25: d['moradores_com_ao_menos_uma_pct'] = (D.obs['q25'][SP] * 100).ravel().round(0)
    d['br_dwgd_direto'] = direto(t).ravel().round(1); d.to_csv(SAI / nome, **FMT)

# conferência com as estações do INMET, 2009-25; as que ficam fora do cálculo da margem estão marcadas
d = le('brasil_conferencia_estacoes_2009_2025.csv')
for j, (nome, casas) in enumerate((('noites_20C', 1), ('noites_25C', 2), ('maior_sequencia_20C', 1), ('maior_sequencia_25C', 1))): d[f'{nome}_painel'] = CF['PAN'][j].round(casas)
d['usada_na_margem'] = np.where(CF['USA'], 'sim', 'não'); d.to_csv(SAI / 'brasil_conferencia_estacoes_2009_2025.csv', **FMT)
# conferência de São Paulo, ano a ano em 20 °C: noites de cada ano na célula da estação e média do município
d = le('conferencia_com_estacoes.csv'); est = pd.read_pickle(D.pasta / 'SS.pkl').reset_index(drop=True); est = est[est.uf == 'SP'].drop_duplicates('est').set_index(est.est.astype(str)[est.uf == 'SP'].drop_duplicates())
LUGAR = {('A713', 'Iperó'): (int(np.flatnonzero(D.cod == 3521002)[0]), 84427), ('A744', 'Bragança Paulista'): (int(est.m['A744']), 82989)}      # a A713 mudou de lugar, e a A744 fica no limite entre duas células
for (e, nome), k in d.groupby([d.estacao.astype(str), 'municipio']).groups.items():
    m, c = LUGAR.get((e, nome), (int(est.m[e]), int(est.cel[e]))); n = np.bincount(ano, np.asarray(RB[D.ref[m]]) + DEL[c][mes].astype('f4') >= 20 - 1e-6); j = d.ano[k].values - 1970
    d.loc[k, 'painel_no_local'] = n[j].round(1); d.loc[k, 'painel_media_ponderada'] = D.obs['ob20'][m][j].astype('f8').round(1)
d.to_csv(SAI / 'conferencia_com_estacoes.csv', **FMT)
print('tabelas gravadas em', SAI)
