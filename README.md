# Noites quentes nos municípios do Brasil, 1970 a 2050

Quantas noites por ano a temperatura não cai abaixo de 20 °C e de 25 °C em cada município brasileiro, e quantas delas vêm seguidas. O observado vai de 1970 a 2025, e a projeção, de 2030 a 2050, com 12 modelos e quatro cenários do IPCC. Os valores são ponderados por onde as pessoas moram e trazem o nível de confiança de cada cidade.

- Painel do Brasil: https://leorossatto-creator.github.io/noites_quentes/brasil.html
- Painel de São Paulo: https://leorossatto-creator.github.io/noites_quentes/

Autor: Leonardo Rossatto Queiroz, doutor em Ciência do Sistema Terrestre (INPE), ORCID [0000-0003-4639-8344](https://orcid.org/0000-0003-4639-8344).

## O que há aqui

| Pasta ou arquivo | Conteúdo |
|---|---|
| `brasil.html`, `index.html`, `brasil/` | Os dois painéis e os dados de cada estado |
| `dados/` | 21 tabelas CSV. O significado de cada campo está em [`dados/DICIONARIO.md`](dados/DICIONARIO.md) |
| `dados/artigo1/` | 26 tabelas das análises de persistência das noites quentes, com [dicionário próprio](dados/artigo1/DICIONARIO.md), e as réplicas dos intervalos |
| `codigo/` | Programas que geram a referência, a correção de Manaus, as contagens, a confiança, a validação e as tabelas |
| `codigo/artigo1/` | Programas do teste de permutação, da decomposição, da auditoria, do aquecimento uniforme, do teste dos 24 dias, da verificação do bootstrap, da razão com o acaso e do confronto com a literatura |
| `CITATION.cff` | Como citar |

## CSV files (in English)

CSV files use UTF-8 encoding, semicolon delimiters and decimal commas. GitHub's table preview reads the decimal comma as a column separator and can report an error on valid files. In Python, read them with `pandas.read_csv(path, sep=";", decimal=",", encoding="utf-8-sig")`. Field definitions, in Portuguese, are in [`dados/DICIONARIO.md`](dados/DICIONARIO.md) and [`dados/artigo1/DICIONARIO.md`](dados/artigo1/DICIONARIO.md).

## Método

A referência diária é o ERA5-Land por município, ajustado por quantis ao nível do BR-DWGD, com dados de 2009 a março de 2024. Cada município é dividido em células de 0,1° (cerca de 11 km), com um desvio mensal próprio, e a contagem de cada célula recebe o peso dos seus moradores no Censo 2022.

Nos arquivos municipais do ERA5-Land de 2024 e de 2025, o último dia de cada mês traz uma hora só. A máxima é igual à mínima nos 5.565 municípios da base, e a mínima fica em média 3,4 °C acima da dos dias vizinhos. São 24 dias. Eles são tratados como ausentes no ajuste por quantis e nos quantis de 1996–2025 que corrigem os modelos. Nas contagens e nas sequências, recebem a média dos dois dias vizinhos, e 31/12/2025, sem dia seguinte na série, recebe o valor da véspera. A mesma troca foi feita no último dia de todos os meses de 1970 a 2023, que têm dado. Em 2006–2023, ela muda a média do país em −0,10 noite de 20 °C e −0,05 noite de 25 °C por ano, e as noites em sequências de dez ou mais em +0,40 e +0,06. Os resultados estão em `dados/teste_dias_vizinhos.csv`.

Em Manaus, o nível vem de três registros da cidade: a estação automática do INMET (A101) e os aeroportos Eduardo Gomes e Ponta Pelada (NOAA/NCEI). A estação convencional (82331) tem registro não homogêneo, com alta de 1,1 a 1,7 °C entre 2008 e 2011 em relação ao ERA5-Land, à A101 e aos aeroportos, e fica fora do nível e do cálculo da margem. As mínimas diárias usadas estão em `dados/manaus_registros_diarios.csv`.

As projeções usam a mínima diária do NEX-GDDP-CMIP6. A correção é um mapeamento de quantis que preserva a mudança projetada por cada modelo, por mês e município, calibrado em 1996–2025. Os quantis corrigidos são postos em ordem crescente. O total de noites e as sequências saem da mesma máscara diária, com as mesmas células e a mesma precisão. Cada ano-alvo é a média de 20 anos, e o valor é a mediana dos 12 modelos.

As sequências são calculadas de duas formas. Em M2, mostrada no painel, a ordem dos dias é a observada em 1996–2025, com o aquecimento de cada modelo. Em M1, é a ordem dos dias do próprio modelo. As tabelas trazem as duas.

## Limites

O teste em período separado é uma reconstrução condicional à referência, porque o ajuste do ERA5-Land usa dados que fazem parte do período avaliado. Em 25 °C, o erro se concentra no Norte: os modelos preveem 29 noites por morador em 1996–2025, e a referência tem 19. Ilhas de calor, praias estreitas e fundos de vale ficam abaixo da resolução. A distribuição da população é a de 2022 em todos os anos.

Em Manaus, as noites de 25 °C em 2006–25 são 53 por ano, e ficam entre 36 e 81 quando um dos três registros sai do ajuste. Os municípios vizinhos seguem com o nível do BR-DWGD, que interpola estações, e podem carregar parte do desvio corrigido na capital. É o caso de Iranduba, Careiro da Várzea e Careiro.

A margem de confiança foi testada em 39 blocos de 5° por 5°, com cada estação avaliada por uma curva que não usa o próprio bloco. O erro medido dividido pela margem prevista fica entre 0,99 e 1,14 no país. Os valores por região estão em `dados/brasil_validacao_da_confianca.csv`. O nível de confiança de cada município está no painel e em `dados/brasil_confianca.csv`.

## Código

| Programa | Lê | Grava |
|---|---|---|
| `baixar/modelos_nasa.py` | `arquivos_nasa.json`, a lista dos 2.748 arquivos do NEX-GDDP-CMIP6 | `nexbr/`, mínima diária de cada modelo no recorte do Brasil |
| `baixar/estacoes_automaticas.py` | Arquivos horários do INMET | Mínima diária das estações automáticas |
| `cadernos/preparacao.ipynb` | Bases originais | `era_mean.npy`, `br_mean.npy`, `cel_br.npz`, `projbr_in.npz`, `SS.pkl` e `est_br.npz` |
| `1_referencia.py` | `era_mean.npy`, `br_mean.npy`, `cel_br.npz`, `projbr_in.npz` | `RB.npy`, a referência diária, e `projbr_in.npz` com os quantis dela |
| `2_noites_quentes.py` | `RB.npy`, `cel_br.npz`, `projbr_in.npz`, `nexbr/` | Contagens observadas e de cada modelo, em M1 e M2 |
| `1b_manaus.py` | `RB.npy` e `dados/manaus_registros_diarios.csv` | A referência de Manaus com o nível dos três registros, no formato que o passo 2 lê |
| `2b_junta_manaus.py` | Saídas do passo 2 para o país e para Manaus | As saídas nacionais com Manaus corrigida |
| `3_confianca.py` | Saídas do passo 2b e estações | `confianca.npz` |
| `4_tabelas.py` | Saídas dos passos 2b e 3 | As tabelas de `dados/` |
| `5_validacao.py` | `confianca.npz` e estações | `brasil_validacao_da_confianca.csv` |
| `6_teste_dias_vizinhos.py` | `RB.npy` e `cel_br.npz` | `teste_dias_vizinhos.csv` |

A lista dos 24 dias sem dado e a média dos dias vizinhos estão em `comum.py`.

```
cd codigo
pip install -r requirements.txt
python 1_referencia.py PASTA PASTA
python 2_noites_quentes.py PASTA OBS 2
python 2_noites_quentes.py PASTA GFDL-ESM4,MPI-ESM1-2-HR,MRI-ESM2-0,MIROC6,ACCESS-ESM1-5,CNRM-ESM2-1,GISS-E2-1-G,CMCC-ESM2,NorESM2-LM,BCC-CSM2-MR,FGOALS-g3,ACCESS-CM2 2
python 1b_manaus.py PASTA ../dados PASTA_MANAUS
python 2_noites_quentes.py PASTA_MANAUS OBS 2
python 2_noites_quentes.py PASTA_MANAUS (a mesma lista de modelos) 2
python 2b_junta_manaus.py PASTA PASTA_MANAUS PASTA_FINAL
python 3_confianca.py PASTA_FINAL
python 4_tabelas.py PASTA_FINAL ../dados PASTA_SAIDA
python 5_validacao.py PASTA_FINAL PASTA_SAIDA
python 6_teste_dias_vizinhos.py PASTA PASTA_SAIDA
```

Conferência em 26/12/2026. Na versão 2.3, todas as etapas foram refeitas com estes programas a partir das entradas guardadas: a referência, as contagens observadas, os 12 modelos, Manaus, a confiança, a validação e as tabelas. Com os dados da versão 2.2, o programa das tabelas devolve as mesmas tabelas da 2.2.

O caderno de preparação é o registro das células que montaram as entradas, sem execução direta de ponta a ponta. As bases originais somam dezenas de gigabytes e ficam nos endereços da lista de fontes. A montagem das páginas HTML fica fora desta pasta.

## Análises de persistência

Cinco análises de um artigo em preparação sobre as sequências de noites quentes, todas com Manaus corrigida.

| Análise | Pergunta |
|---|---|
| Permutação | As noites quentes vêm mais agrupadas do que viriam ao acaso dentro de cada mês? |
| Decomposição em três fatores | Quanto da mudança desde 1970–1989 vem da frequência das noites, da distribuição do calor entre os anos e da ordem dos dias? |
| Auditoria da referência | O ERA5-Land e o BR-DWGD reproduzem a duração das sequências medida em 648 estações do INMET e em 29 aeroportos? |
| Aquecimento uniforme | O que acontece com as noites e com as sequências quando todos os dias ficam até 2 °C mais quentes? |
| Tratamento dos 24 dias | O resultado muda quando os 24 dias de 2024 e 2025 são excluídos ou reconstruídos por estações do INMET? |

| Programa em `codigo/artigo1/` | Lê | Grava |
|---|---|---|
| `a1_base.py` | `RB.npy`, `cel_br.npz`, `br_mean.npy` e as saídas de `1b_manaus.py` | A base do artigo, com as quatro linhas de Manaus |
| `a2_replicas.py` | A base do artigo | As réplicas da decomposição nacional |
| `a3_permutacao_decomposicao.py` | A base do artigo e as réplicas | `medias_por_morador.csv`, `permutacao_*.csv`, `decomposicao_cenarios.csv`, `decomposicao_tres_fatores.csv` e `ordem_dos_dias_media_nacional.csv` |
| `a4_estacoes_longas.py` | Estações, a referência e as réplicas | `estacoes_longas.csv` e `decomposicao_estacoes*.csv` |
| `a5_auditoria.py` | Estações, aeroportos, as três bases e as tabelas de a3 e a4 | `auditoria_*.csv` |
| `a6_aquecimento_uniforme.py` | A base do artigo | `aquecimento_uniforme_*.csv` |
| `a7_tratamento_dos_24_dias.py` | A base do artigo e as estações | `sensibilidade_24_dias.csv` e `validacao_da_reconstrucao.csv` |
| `a8_verificacao_norte_sem_manaus.py` | A base do artigo e as réplicas das versões 2.2 e 2.3 | `verificacao_bootstrap_norte_sem_manaus.csv` |
| `a9_razao_com_o_acaso.py` | As tabelas e as réplicas de `dados/artigo1/` | `razao_observado_esperado.csv` |
| `a10_confronto_com_a_literatura.py` | As tabelas de `dados/` e de `dados/artigo1/` | `confronto_com_a_literatura.csv` |
| `../baixar/aeroportos_noaa.py` | Arquivos diários da NOAA/NCEI | `gsod.pkl`, a mínima diária dos aeroportos |

`nucleo.py` e `nucleo_estacoes.py` guardam as contagens e as trocas usadas por esses programas. A parte pesada está em `tresf.cpp`, compilado com o `g++` na primeira execução.

```
cd codigo
python baixar/aeroportos_noaa.py PASTA
cd artigo1
python a1_base.py PASTA PASTA_MANAUS PASTA_ARTIGO
python a3_permutacao_decomposicao.py PASTA_ARTIGO ../../dados/artigo1/replicas PASTA_SAIDA
python a4_estacoes_longas.py PASTA ../../dados/artigo1/replicas PASTA_SAIDA
python a5_auditoria.py PASTA PASTA_SAIDA PASTA_SAIDA
python a6_aquecimento_uniforme.py PASTA_ARTIGO PASTA_SAIDA
python a7_tratamento_dos_24_dias.py PASTA PASTA_ARTIGO PASTA_SAIDA
python a8_verificacao_norte_sem_manaus.py PASTA_ARTIGO REPLICAS_22 ../../dados/artigo1/replicas PASTA_SAIDA
python a9_razao_com_o_acaso.py ../../dados/artigo1 PASTA_SAIDA
python a10_confronto_com_a_literatura.py ../../dados PASTA_SAIDA
```

As réplicas nacionais levam cerca de uma hora em dois núcleos e por isso acompanham as tabelas, em `dados/artigo1/replicas/`. O comando que gera cada arquivo está no cabeçalho de `a2_replicas.py` e de `a4_estacoes_longas.py`. `REPLICAS_22` é a mesma pasta na versão 2.2 (`git show v2.2:dados/artigo1/replicas/ARQUIVO`).

Conferência em 26 e 27/12/2026. As 25 tabelas e as réplicas nacionais foram refeitas com estes programas e com as sementes indicadas neles. As réplicas das estações são as mesmas da versão 2.2, porque não usam o ERA5-Land. Na versão 2.2, a correção de Manaus entrou depois dos primeiros sorteios, com outros embaralhamentos, e isso alargava os intervalos da maior sequência nas médias que incluem o Norte. Em 2.3, todas as réplicas usam os mesmos embaralhamentos. No Norte, com a ordem dos dias do BR-DWGD, a mudança do excesso da maior sequência passa de 0,75 (0,19 a 1,28) para 0,75 (0,49 a 1,01). No Norte sem Manaus, passa de 0,51 (−0,10 a 1,07) para 0,51 (0,32 a 0,70), e com outros quatro embaralhamentos os limites novos variam no máximo 0,02. A comparação completa está no [dicionário das tabelas](dados/artigo1/DICIONARIO.md).

Em 01/01/2027 entrou a tabela `confronto_com_a_literatura.csv`, que `a10_confronto_com_a_literatura.py` grava a partir das tabelas publicadas, com as versões do `requirements.txt`. Ela põe a tendência das noites a 20 °C na referência ao lado da publicada nas estações (Regoto et al. 2021, [10.1002/joc.7119](https://doi.org/10.1002/joc.7119)) e traduz em noites a diferença de aquecimento entre a referência e as estações longas.

## Fontes

| Base | Endereço |
|---|---|
| ERA5-Land por município | Zenodo [10036211](https://doi.org/10.5281/zenodo.10036211) (1950–2022), [10947952](https://doi.org/10.5281/zenodo.10947952) (2023), [15748125](https://doi.org/10.5281/zenodo.15748125) (2024) e [18257037](https://doi.org/10.5281/zenodo.18257037) (2025) |
| BR-DWGD 3.2.3 por município | Zenodo [13906834](https://doi.org/10.5281/zenodo.13906834), a partir de Xavier et al. (2022), [10.1002/joc.7731](https://doi.org/10.1002/joc.7731) |
| Grade de 0,1° derivada do BR-DWGD | ClimExt-Brazil, Zenodo [15775332](https://doi.org/10.5281/zenodo.15775332) |
| Modelos climáticos | NEX-GDDP-CMIP6, NASA (NCCS THREDDS) |
| Estações do INMET | Zenodo [19964979](https://doi.org/10.5281/zenodo.19964979) (automáticas) e [17634937](https://doi.org/10.5281/zenodo.17634937) (convencionais) |
| Aeroportos de Manaus | NOAA/NCEI, [Global Surface Summary of the Day](https://www.ncei.noaa.gov/data/global-summary-of-the-day/), registros 82111099999 (Eduardo Gomes, SBEG) e 82332099999 (Ponta Pelada, SBMN) |
| Aeroportos da auditoria | NOAA/NCEI, Global Surface Summary of the Day, [gov.noaa.ncdc:C00516](https://www.ncei.noaa.gov/data/global-summary-of-the-day/), aeroportos brasileiros de 1970 a 2025. Os 29 usados estão em `dados/artigo1/auditoria_aeroportos.csv` |
| População e malha municipal | IBGE, grade estatística de 1 km do Censo 2022 e malha de 2025 |
| Aquecimento global e sensibilidade dos modelos | IPCC AR6 WGI e Hausfather et al. (2022), Zenodo [6476375](https://doi.org/10.5281/zenodo.6476375) |

## Versões

**2.3.1** (27/12/2026). Acrescenta às análises de persistência a tabela da razão entre o observado e o esperado ao acaso, com intervalos, e o programa que a gera. O dicionário passa a explicar por que a maior sequência a 20 °C aparece como 106,5 na série completa e como 105,5 quando 2006–2025 é tratado como período isolado. Os dados, as projeções e as páginas do painel são os da 2.3. DOI [10.5281/zenodo.25674186](https://doi.org/10.5281/zenodo.25674186).

**2.3** (26/12/2026). Trata os 24 dias de 2024 e 2025 em que os arquivos municipais do ERA5-Land trazem uma hora só, o último de cada mês. Na média do país, as noites de 25 °C por morador passam de 22,8 para 19,9 em 2024, de 11,9 para 8,9 em 2025 e de 8,9 para 8,7 por ano em 2006–25. As de 20 °C passam de 166,8 para 166,5 por ano em 2006–25. As noites de 25 °C em sequências de dez ou mais seguem em 2,2. Em 2050, no cenário médio, o total de 25 °C passa de 27,4 para 27,2. Nas 44 estações paulistas, a média de 2023–25 é de 1,5 noite de 25 °C por ano, e o painel, nos mesmos locais, passa de 2,8 para 2,0. O nível de confiança de 2006–25 mudou em 2.729 municípios em ao menos uma das quatro medidas, e no total de 25 °C, 2.471 passam ao nível muito alto, todos com média abaixo de 0,4 noite por ano. As tabelas e as réplicas das análises de persistência foram refeitas. Entram o teste da média dos dias vizinhos, a comparação de três tratamentos dos 24 dias e a verificação do bootstrap no Norte sem Manaus, com os programas deles. DOI [10.5281/zenodo.25668335](https://doi.org/10.5281/zenodo.25668335).

**2.2** (25/12/2026). Corrige a referência de Manaus, cujo nível acompanhava um único registro não homogêneo, o da estação 82331. Em 2006–25, a cidade passa de 193 para 53 noites de 25 °C por ano, e a maior sequência, de 46 para 11. Na média do país, 2006–25 passa de 10,4 para 8,9 noites por morador. As noites e as sequências dos outros municípios são as mesmas da 2.1. A margem de confiança foi recalculada sem a 82331, e em 362 municípios além de Manaus o nível de 2006–25 mudou em ao menos uma das quatro medidas. Entram a validação da margem por região, os registros diários de Manaus e os programas da correção. Entram também o código e as tabelas das análises de persistência: permutação, decomposição, auditoria da referência e aquecimento uniforme. DOI [10.5281/zenodo.25643201](https://doi.org/10.5281/zenodo.25643201).

**2.1** (25/12/2026). Os quantis corrigidos passam a ser postos em ordem crescente, no lugar de um máximo acumulado que empurrava as projeções para cima. Total e sequências usam a mesma máscara diária. As tabelas de sequência ganham o método e a cronologia, e a leitura com a ordem dos modelos entra em arquivo próprio. Código, README e dicionário de dados passam a acompanhar o repositório. DOI [10.5281/zenodo.25638687](https://doi.org/10.5281/zenodo.25638687).

**2.0** (25/12/2026). Brasil inteiro, limiar de 25 °C, noites seguidas e nível de confiança por município. DOI [10.5281/zenodo.25633122](https://doi.org/10.5281/zenodo.25633122).

## Como citar

QUEIROZ, Leonardo Rossatto. **Noites quentes nos municípios do Brasil, 1970 a 2050**. Versão 2.3.1. Zenodo, 2026. DOI: [10.5281/zenodo.25674186](https://doi.org/10.5281/zenodo.25674186).

Para citar o trabalho sem fixar a versão, use [10.5281/zenodo.25633121](https://doi.org/10.5281/zenodo.25633121), que leva sempre à mais recente.

Licença [CC BY 4.0](LICENSE).
