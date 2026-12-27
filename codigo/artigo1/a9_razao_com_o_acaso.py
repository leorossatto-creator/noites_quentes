"""Razão entre as noites observadas em sequências e as esperadas ao acaso, a 25 °C, com intervalos.

Uso: python a9_razao_com_o_acaso.py PASTA_TABELAS PASTA_SAIDA

Lê    PASTA_TABELAS   dados/artigo1, com decomposicao_cenarios.csv e as réplicas de a2_replicas.py na pasta replicas
Grava razao_observado_esperado.csv

O excesso é o observado menos o esperado ao acaso, e a razão é o observado dividido por ele. As duas medidas podem andar em sentidos
opostos: quando a frequência sobe, a base ao acaso cresce mais depressa que o excesso, e a razão cai.
A estimativa vem de decomposicao_cenarios.csv, calculada em todas as células habitadas. O intervalo vem dos percentis 2,5 e 97,5 das
réplicas, que sorteiam os anos de cada período em blocos de quatro e juntam as células de cada município em classes de 0,2 °C.
A última coluna troca só a frequência pela do período recente e mantém a distribuição entre os anos e a ordem dos dias de 1970-1989.
Ficam fora as linhas em que se esperam menos de 0,01 noite por morador ao ano em 1970-1989, porque a razão entre valores tão pequenos
não é informativa."""
import sys, pathlib, numpy as np, pandas as pd

TAB, SAI = map(pathlib.Path, sys.argv[1:3]); SAI.mkdir(parents=True, exist_ok=True)
MEDIDAS = ['maior sequência', '5 ou mais', '7 ou mais', '10 ou mais', '14 ou mais']
REGIOES = ['Brasil', 'Norte', 'Nordeste', 'Centro-Oeste', 'Sudeste', 'Sul', 'Brasil sem Manaus', 'Norte sem Manaus', 'Manaus']     # na ordem das réplicas
CENARIOS = [(o, a, f) for o in (1, 2) for a in (1, 2) for f in (1, 2)]      # período da ordem dos dias, da distribuição entre os anos e da frequência
MINIMO = .01

c = pd.read_csv(TAB / 'decomposicao_cenarios.csv', sep=';', decimal=',', encoding='utf-8-sig'); c = c[c.limiar_C == 25]
P = {k: (x.observado, x.esperado_ao_acaso) for k, x in c.set_index(['ordem_dos_dias', 'regiao', 'medida', 'periodo_da_ordem', 'periodo_da_distribuicao_entre_anos', 'periodo_da_frequencia']).iterrows()}
linhas = []
for ordem, arquivo in (('ERA5-Land', 'nacional_ordem_era5land.npz'), ('BR-DWGD', 'nacional_ordem_br_dwgd.npz')):
    q = np.load(TAB / 'replicas' / arquivo); O, E = q['O'][1:].astype(float), q['E'][1:].astype(float)        # a réplica 0 são os dados sem sorteio
    replica = lambda k, r, m: O[:, CENARIOS.index(k), r, m + 1] / E[:, 2 * (k[1] - 1) + k[2] - 1, r, m]       # O tem as noites por ano na posição 0
    for r, regiao in enumerate(REGIOES):
        for m, medida in enumerate(MEDIDAS):
            ponto = {k: P[(ordem, regiao, medida) + k] for k in CENARIOS}
            if min(ponto[1, 1, 1][1], E[:, 0, r, m].min()) <= 0 or ponto[1, 1, 1][1] < MINIMO: continue
            e = {k: ponto[k][0] / ponto[k][1] for k in ((1, 1, 1), (2, 2, 2), (1, 1, 2))}; a, b = replica((1, 1, 1), r, m), replica((2, 2, 2), r, m)
            l = dict(limiar_C=25, ordem_dos_dias=ordem, periodo_recente='2006-2025' if ordem == 'ERA5-Land' else '2006-2023', regiao=regiao, medida=medida)
            for nome, v, x in (('razao_1970_1989', e[1, 1, 1], a), ('razao_periodo_recente', e[2, 2, 2], b), ('mudanca_da_razao', e[2, 2, 2] - e[1, 1, 1], b - a)):
                l[nome] = v; l[nome + '_ic95_inf'], l[nome + '_ic95_sup'] = np.percentile(x, [2.5, 97.5])
            linhas.append(l | dict(razao_so_com_a_frequencia_recente=e[1, 1, 2], observado_so_com_a_frequencia_recente=ponto[1, 1, 2][0], replicas=len(O)))
d = pd.DataFrame(linhas).round(4); d.to_csv(SAI / 'razao_observado_esperado.csv', index=False, sep=';', decimal=',', encoding='utf-8-sig')
print(len(d), 'linhas'); print(d[(d.ordem_dos_dias == 'ERA5-Land') & (d.regiao == 'Brasil')].drop(columns=['limiar_C', 'ordem_dos_dias', 'periodo_recente', 'regiao']).round(2).to_string(index=False))
