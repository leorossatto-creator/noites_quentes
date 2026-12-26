# Dicionário de dados

Tabelas da versão 2.3. Todas usam ponto e vírgula como separador, vírgula como decimal e UTF-8 com BOM, e abrem direto no Excel em português. Em Python: `pd.read_csv(arquivo, sep=';', decimal=',', encoding='utf-8-sig')`. Em R: `read_csv2(arquivo)`.

**Noite quente** é o dia com temperatura mínima igual ou superior ao limiar, de 20 °C ou de 25 °C, indicado no nome do arquivo. Quando o nome não traz o limiar, vale 20 °C. Os valores de um município são médias dos moradores, com a população do Censo 2022.

## Tabelas

| Arquivo | Linhas | Cada linha é | Conteúdo |
|---|---|---|---|
| `brasil_projecoes_20C.csv`, `brasil_projecoes_25C.csv` | 111.400 | município, cenário e ano-alvo | Noites por ano |
| `brasil_observado_20C_1970_2025.csv`, `brasil_observado_25C_1970_2025.csv` | 5.570 | município | Noites em cada ano, uma coluna por ano |
| `brasil_sequencias_20C.csv`, `brasil_sequencias_25C.csv` | 111.400 | município, cenário e ano-alvo | Maior sequência de noites seguidas no ano, com a ordem observada dos dias (M2). É a leitura mostrada no painel |
| `brasil_sequencias_20C_ordem_dos_modelos.csv`, `brasil_sequencias_25C_ordem_dos_modelos.csv` | 111.400 | município, cenário e ano-alvo | A mesma medida, com a ordem dos dias dos modelos (M1) |
| `brasil_sequencias_observado_20C_1970_2025.csv`, `brasil_sequencias_observado_25C_1970_2025.csv` | 5.570 | município | Maior sequência em cada ano, uma coluna por ano |
| `brasil_confianca.csv` | 22.280 | município e medida | Margem típica e nível de confiança |
| `brasil_conferencia_estacoes_2009_2025.csv` | 723 | estação do INMET | Estação e painel no mesmo local e nos mesmos dias |
| `brasil_validacao_da_confianca.csv` | 24 | medida e região | Erro medido nas estações comparado com a margem prevista sem o bloco de cada uma |
| `manaus_registros_diarios.csv` | 17.837 | dia, de 1973 a 2025 | Mínima diária dos três registros que dão o nível de Manaus |
| `projecoes_por_municipio.csv`, `projecoes_por_municipio_25C.csv` | 12.900 | município de São Paulo, cenário e ano-alvo | Noites por ano |
| `projecoes_por_modelo.csv` | 12.900 | município de São Paulo, cenário e ano-alvo | Noites de 20 °C por ano em cada um dos 12 modelos, uma coluna por modelo |
| `observado_1970_2025_ponderado.csv`, `observado_1970_2025_ponderado_25C.csv` | 36.120 | município de São Paulo e ano | Noites observadas |
| `conferencia_com_estacoes.csv` | 477 | estação paulista e ano | Noites de 20 °C na estação e no painel |
| `teste_dias_vizinhos.csv` | 16 | medida e período | Contagens com o dado e com a média dos dias vizinhos no último dia de cada mês |

As tabelas das análises de persistência ficam em `artigo1/`, com [dicionário próprio](artigo1/DICIONARIO.md).

As tabelas nacionais têm 5.570 municípios. Fernando de Noronha fica fora, porque a grade não cobre a ilha.

## Campos comuns

| Campo | Significado |
|---|---|
| `cod_ibge` | Código do município no IBGE, com 7 dígitos |
| `municipio`, `uf` | Nome e sigla do estado, malha municipal de 2025 |
| `cenario` | SSP1-2.6 (leve), SSP2-4.5 (médio), SSP3-7.0 (alternativo) e SSP5-8.5 (grave) |
| `ano` | Ano observado |
| `ano_alvo` | 2030, 2035, 2040, 2045 ou 2050 |
| `media_de` | Janela de 20 anos em torno do ano-alvo. 2050 cobre 2041 a 2060. Janelas vizinhas têm 15 anos em comum. Nas sequências em M2, é a janela de onde vem o aquecimento |
| `p10_modelos`, `p90_modelos` | Faixa de 10% a 90% dos 12 modelos |
| `observado_1970_1989`, `observado_2006_2025` | Média observada em cada período, na mesma unidade da tabela |
| `modelos_com_aumento` | Quantos dos 12 modelos ficam acima da média de 2006–25 |

## Noites por ano

| Campo | Significado | Unidade |
|---|---|---|
| `noites_mediana` | Mediana dos 12 modelos | noites por ano |
| `noites` | Valor observado no ano | noites |
| `parte_habitada_mais_fresca`, `parte_habitada_mais_quente` | Menor e maior valor entre as células de 11 km com 1% ou mais dos moradores | noites por ano |
| `aumento_desde_2006_2025` | Mediana menos a média observada em 2006–25 | noites por ano |
| `chance_ao_menos_uma_pct`, `chance_p10_pct`, `chance_p90_pct` | Parte dos 20 anos da janela com ao menos uma noite de 25 °C onde a pessoa mora: mediana e faixa dos modelos | % |
| `chance_observada_2006_2025_pct` | A mesma parte nos anos observados | % |
| `moradores_com_ao_menos_uma_pct` | Moradores com ao menos uma noite de 25 °C naquele ano | % |
| `br_dwgd_direto` | Contagem com o BR-DWGD sem ajuste. Depois de 20/03/2024, quando essa base termina, usa a série ajustada. Serve de comparação | noites |
| `aquecimento_global_C`, `aquecimento_p5_C`, `aquecimento_p95_C` | Aquecimento global na janela, em relação a 1850–1900: melhor estimativa e faixa de 5% a 95% do IPCC (AR6) | °C |

## Sequências

| Campo | Significado | Unidade |
|---|---|---|
| `maior_sequencia_mediana` | Maior número de noites seguidas no ano, média dos anos e mediana dos 12 modelos. Uma sequência que vem do ano anterior mantém a contagem, com teto de 365 | noites |
| `chance_10_seguidas_pct`, `chance_p10_pct`, `chance_p90_pct` | Parte dos anos em que a maior sequência chega a 10 noites: mediana e faixa dos modelos | % |
| `chance_observada_2006_2025_pct` | A mesma parte nos anos observados | % |
| `metodo` | M2, ordem observada dos dias com o aquecimento de cada modelo, ou M1, ordem dos dias do próprio modelo | |
| `cronologia_base` | De onde vem a ordem dos dias: `observada 1996-2025` ou `modelo` com a janela | |
| `anos_cronologia` | Quantos anos entram na média e na chance: 30 em M2 e 20 em M1 | anos |

No teste em período separado, cada método erra menos em parte das regiões. A diferença entre os dois é pequena na média do país e grande na Amazônia.

## Confiança

| Campo | Significado |
|---|---|
| `medida` | `noites_20C`, `noites_25C`, `maior_sequencia_20C` ou `maior_sequencia_25C` |
| `valor_2006_2025` | Média observada da medida |
| `margem_tipica`, `margem_tipica_2006_2025`, `margem_2050_*` | Desvio médio das estações do INMET em lugares com a mesma sensibilidade, em noites. Nas projeções soma, em quadratura, o erro do teste em período separado. É uma regra prática, diferente de um erro-padrão |
| `confianca`, `confianca_2006_2025`, `confianca_2050_*` | muito alta (margem de até 5% do valor), alta (15%), média (35%), baixa (70%) ou muito baixa. Os nomes são da escala do IPCC, e os cortes são deste estudo |
| `mudanca_por_meio_grau` | Quantas noites mudam quando a mínima muda 0,5 °C |
| `tem_estacao` | `sim` quando há estação do INMET no município |

Abaixo de 5 noites, a margem é comparada com 5. Margem de até uma noite dá ao menos nível médio. Com mudança de uma noite ou mais, menos de 10 modelos na mesma direção limitam o nível a médio, e menos de 8, a baixo. A projeção não recebe nível acima do valor atual, e a sequência não recebe nível acima do total de noites.

## Conferência com estações

| Campo | Significado |
|---|---|
| `estacao`, `tipo` | Código do INMET e tipo, automática ou convencional |
| `lat`, `lon` | Coordenadas em graus decimais |
| `noites_*_estacao`, `noites_*_painel` | Noites por ano na estação e na célula do painel onde ela está, de 2009 a 2025, nos mesmos dias |
| `maior_sequencia_*_estacao`, `maior_sequencia_*_painel` | Maior sequência do ano, média dos anos com 350 dias válidos ou mais. Vazio com menos de três anos assim |
| `usada_na_margem` | `sim` quando a estação entra no cálculo da margem típica. Ficam fora Abrolhos, no mar, e a convencional de Manaus (82331), de registro não homogêneo |
| `dias_validos` | Dias com medição no ano. `noites_estacao` já vem corrigida para o ano inteiro |
| `painel_no_local`, `painel_media_ponderada` | Painel na célula da estação e na média dos moradores do município |

## Validação da confiança

O país é dividido em 39 blocos de 5° por 5°. Cada estação recebe a margem de uma curva calculada só com os outros blocos.

| Campo | Significado |
|---|---|
| `medida`, `regiao` | Uma das quatro medidas da tabela de confiança, no Brasil ou em uma das cinco regiões |
| `estacoes` | Estações na conta |
| `erro_medio_medido` | Média da diferença absoluta entre estação e painel, em noites |
| `margem_media_prevista` | Média da margem que essas estações receberam, em noites |
| `razao` | Erro medido dividido pela margem prevista. Acima de 1, a margem é menor que o erro |
| `razao_ic95_inferior`, `razao_ic95_superior` | Intervalo de 95%, com 6.000 sorteios de blocos inteiros |

## Teste da média dos dias vizinhos

O último dia de cada mês de 2024 e de 2025 não tem dado utilizável no ERA5-Land por município. Na referência, ele recebe a média dos dois dias vizinhos. A tabela mostra a mesma troca no último dia de todos os meses de 1970 a 2023, em que o dado existe. São 12 dias trocados por ano, e os valores são médias do país por morador.

| Campo | Significado |
|---|---|
| `medida`, `periodo` | Contagem e limiar, ou temperatura, em 1970–1989 e em 2006–2023 |
| `com_o_dado`, `com_a_media_dos_vizinhos` | Média do período com o dado original e com a troca |
| `diferenca` | Valor com a troca menos valor com o dado. Na linha do erro típico, é a raiz do erro quadrático médio nos próprios dias, em °C |
| `menor_diferenca`, `maior_diferenca` | Menor e maior diferença entre os anos ou, na temperatura, entre os dias |

## Registros diários de Manaus

| Campo | Significado | Unidade |
|---|---|---|
| `data` | Dia | |
| `A101_C` | Estação automática do INMET, usada a partir de 2005 | °C |
| `SBEG_F` | Aeroporto Eduardo Gomes, NOAA/NCEI 82111099999 | °F, como na fonte |
| `SBMN_F` | Aeroporto Ponta Pelada, NOAA/NCEI 82332099999 | °F, como na fonte |

O tratamento está em `codigo/1b_manaus.py`.
