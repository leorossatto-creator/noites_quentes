"""Confronto dos resultados com a literatura: seis contas feitas só com as tabelas publicadas.

Uso: python a10_confronto_com_a_literatura.py PASTA_DADOS PASTA_SAIDA

Lê    PASTA_DADOS            dados, com brasil_observado_20C_1970_2025.csv e brasil_conferencia_estacoes_2009_2025.csv
      PASTA_DADOS/artigo1    permutacao_series_anuais.csv, aquecimento_uniforme_regioes.csv, auditoria_nivel_por_periodo.csv e
                             estacoes_longas.csv
Grava confronto_com_a_literatura.csv, com uma linha por valor

1. Tendência por morador. Inclinação de Theil-Sen das noites por ano em cada região, em noites por década, com intervalo de 95%, de 1970
   a 2017, o período mais próximo do das estações publicadas, e de 1970 a 2025.
2. Tendência nos municípios com estação convencional. A mesma inclinação, a 20 °C e de 1970 a 2017, em cada um dos 134 municípios com
   estação convencional do INMET, sem a 82331, de Manaus; média e erro-padrão por região. Ao lado fica a tendência publicada das noites
   acima de 20 °C nas estações: Regoto et al. (2021), Tabela 2, índice TR20, média e erro-padrão das tendências de 247 estações com
   registro a partir de 1961 (10.1002/joc.7119). Os valores publicados entram aqui como constantes.
3. Deriva em noites. A referência esquenta menos que as 72 estações longas sem degrau de 1,0 °C (auditoria_nivel_por_periodo.csv). Essa
   diferença é levada ao aquecimento uniforme a 20 °C, por interpolação linear entre os passos de 0,25 °C. A conta supõe que a deriva
   medida nas estações vale para todos os moradores. A 25 °C ela não é feita: a resposta acelera, e o aquecimento uniforme parte de
   2006-2025, de modo que o valor não traduziria a mudança desde 1970-1989.
4. Parcela do Norte e do Nordeste nas noites a 25 °C do país em 2006-2025. Os pesos das regiões são os que devolvem a série do Brasil
   a partir das cinco séries regionais, por mínimos quadrados nos 56 anos e nos dois limiares. O maior resíduo é impresso.
5. Degraus das 91 estações longas. Quantos são para cima e quantos para baixo na estação, a mediana em cada região e quantos chegam a
   0,75 °C. Esse corte não tem empate em estacoes_longas.csv, que guarda o degrau com duas casas; os de 0,5 e de 1,0 °C têm.
6. Estações do INMET no município de São Paulo. Noites a 20 °C na estação e na célula do painel onde ela está, de 2009 a 2025."""
import sys, pathlib, numpy as np, pandas as pd
from scipy.stats import theilslopes

DAD, SAI = map(pathlib.Path, sys.argv[1:3]); ART = DAD / 'artigo1'; SAI.mkdir(parents=True, exist_ok=True)
FMT = dict(sep=';', decimal=',', encoding='utf-8-sig'); le = lambda arquivo: pd.read_csv(arquivo, **FMT)
REGIOES = ['Norte', 'Nordeste', 'Centro-Oeste', 'Sudeste', 'Sul']
UF_REGIAO = dict(zip('RO AC AM RR PA AP TO MA PI CE RN PB PE AL SE BA MG ES RJ SP PR SC RS MS MT GO DF'.split(), ['Norte'] * 7 + ['Nordeste'] * 9 + ['Sudeste'] * 4 + ['Sul'] * 3 + ['Centro-Oeste'] * 4))
REGOTO = {'Brasil': (11.59, .96), 'Norte': (12.65, 2.28), 'Nordeste': (11.6, 1.92), 'Centro-Oeste': (16.93, 4.22), 'Sudeste': (11.93, 1.2), 'Sul': (5.12, 1.03)}      # TR20, dias por década: média e erro-padrão
PERIODOS = ((1970, 2017), (1970, 2025)); MANAUS_CONVENCIONAL = '82331'; CORTE = .75; DECADA = 'noites por década'
pt = lambda v, casas=1: f'{v:.{casas}f}'.replace('.', ',').replace('-', '−')
L = []


def linha(conta, limiar, regiao, periodo, item, valor, inf=np.nan, sup=np.nan, ep=np.nan, n=None, unidade=''):
    L.append(dict(conta=conta, limiar_C=limiar, regiao=regiao, periodo=periodo, item=item, valor=valor, ic95_inf=inf, ic95_sup=sup, erro_padrao=ep, n=n, unidade=unidade))


def sen(y, x):                                      # inclinação de Theil-Sen e limites de 95%, por década
    r = theilslopes(np.asarray(y, float), np.asarray(x, float), .95); return 10 * r[0], 10 * r[2], 10 * r[3]


# 1. tendência por morador
s = le(ART / 'permutacao_series_anuais.csv'); T = {}
for (t, r), d in s.groupby(['limiar_C', 'regiao'], sort=False):
    d = d.sort_values('ano')
    for a, b in PERIODOS:
        k = d[(d.ano >= a) & (d.ano <= b)]; T[t, r, a, b] = sen(k.noites, k.ano); linha('tendência por morador', t, r, f'{a}-{b}', 'inclinação de Theil-Sen', *T[t, r, a, b], n=len(k), unidade=DECADA)

# 2. tendência nos municípios com estação convencional, ao lado da publicada nas estações
ob = le(DAD / 'brasil_observado_20C_1970_2025.csv'); cf = le(DAD / 'brasil_conferencia_estacoes_2009_2025.csv'); cf['estacao'] = cf.estacao.astype(str)
conv = cf[(cf.tipo == 'convencional') & (cf.estacao != MANAUS_CONVENCIONAL)]; assert not conv.duplicated(['municipio', 'uf']).any()
anos = np.arange(PERIODOS[0][0], PERIODOS[0][1] + 1); m = conv[['estacao', 'municipio', 'uf']].merge(ob, on=['municipio', 'uf'], how='left', validate='one_to_one'); assert m[str(anos[0])].notna().all()
m['inclinacao'] = [sen(y, anos)[0] for y in m[[str(a) for a in anos]].values]; m['regiao'] = m.uf.map(UF_REGIAO); M = {}
for r in ['Brasil'] + REGIOES:
    v = m.inclinacao if r == 'Brasil' else m.inclinacao[m.regiao == r]; M[r] = (v.mean(), v.std(ddof=1) / np.sqrt(len(v)), len(v))
    linha('tendência nos municípios com estação convencional', 20, r, f'{anos[0]}-{anos[-1]}', 'média das inclinações de Theil-Sen', M[r][0], ep=M[r][1], n=M[r][2], unidade=DECADA)
    linha('tendência nos municípios com estação convencional', 20, r, 'registros a partir de 1961', 'tendência publicada nas estações (Regoto et al. 2021)', REGOTO[r][0], ep=REGOTO[r][1], n=247 if r == 'Brasil' else None, unidade=DECADA)

# 3. deriva da referência em relação às estações longas, em noites a 20 °C
au = le(ART / 'auditoria_nivel_por_periodo.csv'); k = au[(au.estacoes == 'degrau abaixo de 1,0 °C') & au.periodo.str.startswith('mudança')]; assert len(k) == 1; k = k.iloc[0]
deriva = -np.array([k.referencia_menos_estacao_C, k.ic95_sup, k.ic95_inf], float)           # estação menos referência, em °C: ponto e limites
u = le(ART / 'aquecimento_uniforme_regioes.csv'); u = u[(u.regiao == 'Brasil') & (u.limiar_C == 20)].sort_values('aquecimento_C'); assert u.aquecimento_C.iloc[0] == 0
noites = np.interp(deriva, u.aquecimento_C.values, u.noites_por_ano.values) - u.noites_por_ano.iloc[0]
linha('deriva da referência em noites', 20, 'Brasil', k.periodo.replace('mudança de ', '').replace(' para ', ' a '), 'estação menos referência', *deriva, n=int(k.n), unidade='°C')
linha('deriva da referência em noites', 20, 'Brasil', '2006-2025', 'noites equivalentes no aquecimento uniforme', *noites, unidade='noites por ano')

# 4. parcela do Norte e do Nordeste nas noites a 25 °C
P = {t: s[s.limiar_C == t].pivot(index='ano', columns='regiao', values='noites') for t in (20, 25)}; A = np.vstack([P[t][REGIOES].values for t in P]); b = np.concatenate([P[t]['Brasil'].values for t in P])
w = np.linalg.lstsq(A, b, rcond=None)[0]; residuo = np.abs(A @ w - b).max(); assert residuo < .01 and abs(w.sum() - 1) < .001 and (w > 0).all()
m25 = P[25].loc[2006:2025, REGIOES].mean().values; parcela = 100 * (w[:2] * m25[:2]).sum() / (w * m25).sum()
linha('parcela do Norte e do Nordeste', 25, 'Norte e Nordeste', '2006-2025', 'parcela das noites do país', parcela, unidade='%')
for r, x in zip(REGIOES, w): linha('parcela do Norte e do Nordeste', None, r, '', 'peso da região na média do país', 100 * x, unidade='%')

# 5. degraus das estações longas
el = le(ART / 'estacoes_longas.csv'); el['regiao'] = el.uf.map(UF_REGIAO); assert not np.isclose(el.degrau_C.abs(), CORTE).any(); G = {}
ITENS = ('degraus para cima na estação', 'degraus para baixo na estação', 'mediana do degrau', f'degraus de {pt(CORTE, 2)} °C ou mais', f'para cima, de {pt(CORTE, 2)} °C ou mais', f'para baixo, de {pt(CORTE, 2)} °C ou mais')
for r in ['Brasil'] + REGIOES:
    v = el.degrau_C if r == 'Brasil' else el.degrau_C[el.regiao == r]
    G[r] = (int((v > 0).sum()), int((v < 0).sum()), v.median(), int((v.abs() >= CORTE).sum()), int((v >= CORTE).sum()), int((v <= -CORTE).sum()))
    for j, (item, x) in enumerate(zip(ITENS, G[r])): linha('degraus das estações longas', None, r, '', item, x, n=len(v), unidade='°C' if j == 2 else 'estações')

# 6. estações do INMET no município de São Paulo
sp = cf[(cf.municipio == 'São Paulo') & (cf.uf == 'SP')].sort_values('noites_20C_estacao')
for x in sp.itertuples():
    linha('estações no município de São Paulo', 20, 'São Paulo (SP)', '2009-2025', f'estação {x.estacao}, {x.tipo}', x.noites_20C_estacao, unidade='noites por ano')
    linha('estações no município de São Paulo', 20, 'São Paulo (SP)', '2009-2025', f'painel na célula da estação {x.estacao}', x.noites_20C_painel, unidade='noites por ano')

d = pd.DataFrame(L); d[['valor', 'ic95_inf', 'ic95_sup', 'erro_padrao']] = d[['valor', 'ic95_inf', 'ic95_sup', 'erro_padrao']].astype(float).round(4)
for c in ('limiar_C', 'n'): d[c] = pd.to_numeric(d[c]).astype('Int64')                    # inteiros, com vazio onde não se aplica
d.to_csv(SAI / 'confronto_com_a_literatura.csv', index=False, **FMT); print('confronto_com_a_literatura.csv', len(d), 'linhas')
v = T[20, 'Brasil', 1970, 2017]; print(f'1. por morador a 20 °C, 1970-2017: {pt(v[0], 2)} noites por década ({pt(v[1], 2)} a {pt(v[2], 2)}); a 25 °C: {pt(T[25, "Brasil", 1970, 2017][0], 2)}')
print(f'2. nos {M["Brasil"][2]} municípios com estação convencional: {pt(M["Brasil"][0], 2)} ± {pt(M["Brasil"][1], 2)}; publicado nas estações: {pt(REGOTO["Brasil"][0], 2)} ± {pt(REGOTO["Brasil"][1], 2)}')
print(f'3. deriva de {pt(deriva[0], 3)} °C ({pt(deriva[1], 3)} a {pt(deriva[2], 3)}): {pt(noites[0])} noites por ano a 20 °C ({pt(noites[1])} a {pt(noites[2])})')
print(f'4. Norte e Nordeste: {pt(parcela)}% das noites a 25 °C em 2006-2025; pesos das regiões {", ".join(pt(100 * x) for x in w)}; maior resíduo {pt(residuo, 4)}')
print(f'5. degraus: {G["Brasil"][0]} para cima e {G["Brasil"][1]} para baixo; mediana de {pt(G["Norte"][2], 2)} °C no Norte e de {pt(G["Nordeste"][2], 2)} °C no Nordeste; {G["Brasil"][3]} de {pt(CORTE, 2)} °C ou mais')
print('6. São Paulo: estações', ', '.join(pt(x, 1) for x in sp.noites_20C_estacao), 'e painel', ', '.join(pt(x, 1) for x in sp.noites_20C_painel))
