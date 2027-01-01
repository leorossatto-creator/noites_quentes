# Tabelas do artigo sobre a persistência das noites quentes

Resultados do teste de permutação, da decomposição em três fatores, da auditoria da referência, do aquecimento uniforme, do tratamento dos 24 dias de 2024 e 2025, da verificação do bootstrap e do confronto com a literatura, com Manaus corrigida. Os programas estão em [`codigo/artigo1`](../../codigo/artigo1). O formato é o mesmo das outras tabelas: ponto e vírgula, vírgula decimal e UTF-8 com BOM.

Todas as médias nacionais e regionais são por morador, com a população do Censo 2022. As noites são contadas por ano.

## Tabelas

| Arquivo | Linhas | Cada linha é | Conteúdo |
|---|---|---|---|
| `medias_por_morador.csv` | 108 | limiar, região e medida | Média de 1970–1989 e de 2006–2025 e a mudança |
| `permutacao_series_anuais.csv` | 1.008 | limiar, região e ano | Valor observado e valor esperado ao acaso em cada ano |
| `permutacao_excesso.csv` | 270 | limiar, ordem dos dias, região, medida e período | Observado, esperado, excesso e razão |
| `decomposicao_cenarios.csv` | 1.080 | os oito cenários de cada medida e região | Valores que entram na decomposição |
| `decomposicao_tres_fatores.csv` | 135 | limiar, ordem dos dias, região e medida | Mudança do excesso e a parte de cada fator |
| `ordem_dos_dias_media_nacional.csv` | 108 | limiar, região e medida | Média de 2006–2023 com a ordem do ERA5-Land e com a do BR-DWGD |
| `estacoes_longas.csv` | 91 | estação do INMET | Estações com registro longo, o degrau de cada uma e o resultado individual |
| `decomposicao_estacoes.csv` | 5 | medida | Decomposição nas 72 estações com degrau menor que 1,0 °C |
| `decomposicao_estacoes_classes.csv` | 4 | classe de duração | Mudança e parte da ordem dos dias em sequências de 5 a 6, 7 a 9, 10 a 13 e 14 ou mais noites |
| `decomposicao_estacoes_por_degrau.csv` | 24 | conjunto de estações e medida | A mesma decomposição com outros cortes de degrau |
| `decomposicao_estacoes_ordem_dos_vizinhos.csv` | 28 | ordem dos dias e medida | A mesma decomposição com a ordem dos dias de estações vizinhas |
| `auditoria_razoes_de_duracao.csv` | 410 | rede, conjunto, limiar, ordem dos dias e medida | Duração com a ordem de outra fonte, dividida pela da ordem do próprio local |
| `auditoria_sensibilidade_nacional.csv` | 5 | medida | Média nacional se a razão das estações valesse para o Norte e o Nordeste inteiros |
| `auditoria_aeroportos.csv` | 29 | aeroporto | Aeroportos da comparação e as noites em sequências de dez ou mais em cada ordem |
| `auditoria_influencia_dos_aeroportos.csv` | 2 | número de aeroportos retirados | Menor e maior razão entre todas as retiradas possíveis |
| `auditoria_pares_aeroporto_estacao.csv` | 71 | aeroporto e estação a menos de 15 km | Mínimas iguais, diferença, correlação e noites, de 2006 a 2025 |
| `auditoria_noites_aeroporto_estacao.csv` | 19 | aeroporto e estação mais próxima | Noites a 25 °C nos mesmos dias, com as duas mínimas em grau inteiro, de 2009 a 2025 |
| `auditoria_correlacao_diaria_norte.csv` | 9 | fonte e distância | Correlação entre um dia e o seguinte dentro do mês, municípios do Norte, 1970–1989 |
| `auditoria_nivel_por_periodo.csv` | 14 | conjunto de estações e período | Diferença entre a referência e as estações longas |
| `aquecimento_uniforme_regioes.csv` | 162 | aquecimento, limiar e região | De 0 a 2 °C somados a todos os dias de 2006–2025, em passos de 0,25 °C |
| `aquecimento_uniforme_municipios.csv` | 5.570 | município | Com 0 e com 1 °C |
| `sensibilidade_24_dias.csv` | 216 | limiar, região, medida e tratamento | Médias, excesso e decomposição com a média dos dias vizinhos, com a exclusão e com a reconstrução dos 24 dias |
| `validacao_da_reconstrucao.csv` | 6 | região | Erro da média dos vizinhos e da reconstrução nos fins de mês de 2009 a 2023, que têm dado |
| `verificacao_bootstrap_norte_sem_manaus.csv` | 38 | ordem dos dias, medida e conjunto | Intervalos no Norte sem Manaus a 25 °C, nas versões 2.2 e 2.3 e com outros embaralhamentos |
| `razao_observado_esperado.csv` | 70 | ordem dos dias, região e medida | Razão entre o observado e o esperado ao acaso nos dois períodos a 25 °C, e a mudança dela, com intervalos |
| `confronto_com_a_literatura.csv` | 98 | conta, limiar, região, período e item | Tendência das noites por morador e nos municípios com estação convencional, ao lado da publicada nas estações; diferença de aquecimento entre referência e estações, em noites; parcela do Norte e do Nordeste a 25 °C; degraus das estações longas; estações do município de São Paulo |

`replicas/` guarda as réplicas do bootstrap, de onde saem os intervalos da decomposição. O conteúdo de cada arquivo está descrito em `a2_replicas.py` e `a4_estacoes_longas.py`. `verificacao_dados_22_ordem_era5land.npz` serve só à verificação do Norte sem Manaus: são as 400 réplicas de `a2_replicas.py` refeitas com os dados da versão 2.2.

## Campos

| Campo | Significado |
|---|---|
| `limiar_C` | Limiar da noite quente, 20 ou 25 °C |
| `regiao` | Brasil, as cinco regiões, Brasil e Norte sem Manaus, e Manaus |
| `medida` | `noites por ano`, `maior sequência` do ano ou noites em sequências de `5 ou mais`, `7 ou mais`, `10 ou mais` e `14 ou mais` |
| `ordem_dos_dias`, `fonte_da_ordem` | Base que dá a ordem dos dias. As noites quentes de cada mês não mudam com ela |
| `esperado_ao_acaso` | Média sobre as ordens possíveis dos dias dentro de cada mês. Exata nas sequências de 5, 7, 10 e 14 ou mais, e média de séries embaralhadas na maior sequência |
| `excesso`, `razao` | Observado menos esperado, e observado dividido pelo esperado |
| `razao_1970_1989`, `razao_periodo_recente`, `mudanca_da_razao` | A mesma razão em cada período, e a segunda menos a primeira |
| `razao_so_com_a_frequencia_recente`, `observado_so_com_a_frequencia_recente` | Razão e valor observado quando só a frequência passa a ser a do período recente |
| `periodo_da_ordem`, `periodo_da_distribuicao_entre_anos`, `periodo_da_frequencia` | De qual período vem cada fator no cenário: 1 é 1970–1989, 2 é o período recente |
| `excesso_periodo_recente` | 2006–2025 com a ordem do ERA5-Land, 2006–2023 com a do BR-DWGD |
| `frequencia`, `distribuicao_entre_anos`, `ordem_dos_dias` | Parte de cada fator na mudança do excesso, em noites (valor de Shapley). As três somam a mudança |
| `parte_da_frequencia_pct` | Parte da frequência dividida pela mudança. Passa de 100% quando os outros fatores são negativos |
| `ordem_em_um_passo` | Parte da ordem dos dias quando ela troca junto com a distribuição entre os anos, como em uma decomposição de dois fatores |
| `tratamento` | O que os 24 dias recebem. Na exclusão, o dia sem dado corta a sequência. A reconstrução cobre 19 dias, porque os registros das estações vão até 31/08/2025, e os outros cinco ficam com a média dos vizinhos |
| `erro_media_dos_vizinhos_C`, `erro_reconstrucao_C` | Raiz do erro quadrático médio da mínima do último dia do mês, pesada pelos moradores. Na reconstrução, o peso da anomalia é calculado sem o ano testado |
| `reducao_do_erro_pct` | Quanto a reconstrução reduz o erro da média dos vizinhos |
| `peso_da_anomalia` | Fator que multiplica a anomalia das estações em cada região |
| `conjunto` | De onde sai o intervalo da verificação: a versão 2.2, os dados da 2.2 com os embaralhamentos da 2.3, a versão 2.3 ou a 2.3 com um de outros quatro embaralhamentos |
| `replicas`, `largura_do_intervalo` | Número de réplicas e distância entre os dois limites da mudança |
| `*_ic95_inf`, `*_ic95_sup` | Intervalo de 95%. Vazio onde não foi calculado |
| `ordem_dos_dias_simultaneo_inf`, `ordem_dos_dias_simultaneo_sup` | Intervalo de 95% simultâneo para as quatro durações |
| `degrau_C`, `data_do_degrau`, `meses_comparados` | Maior mudança de média na diferença mensal entre estação e referência, a data dela e o número de meses usados |
| `na_estimativa_principal` | `sim` quando o degrau é menor que 1,0 °C |
| `locais` | Estações ou aeroportos na conta |
| `duracao_media_na_ordem_de_comparacao` | Média entre os locais da medida na ordem que serve de base à razão. Com valores perto de zero, a razão se apoia em poucas noites |
| `municipio`, `uf` em `auditoria_aeroportos.csv` | Município da célula habitada mais próxima do aeroporto, usada para ler o ERA5-Land e o BR-DWGD |
| `minimas_iguais_pct` | Percentual dos dias em que a mínima do aeroporto e a da estação coincidem |
| `referencia_menos_estacao_C` | Média da diferença, em °C, nas estações com 1.000 dias válidos ou mais no período |
| `conta`, `item` | Em `confronto_com_a_literatura.csv`, a conta a que a linha pertence, entre as seis descritas no cabeçalho de `a10_confronto_com_a_literatura.py`, e o valor que a linha traz. Nessa tabela, `regiao` traz também `Norte e Nordeste` e `São Paulo (SP)` |
| `periodo` em `confronto_com_a_literatura.csv` | Anos a que o valor se refere. Vazio nos degraus e nos pesos das regiões |
| `valor`, `erro_padrao`, `n`, `unidade` | O valor, o erro-padrão onde ele é uma média, o número de anos, municípios ou estações na conta, e a unidade. As tendências de Regoto et al. (2021) entram como constantes, com o erro-padrão publicado |

## Por que a maior sequência a 20 °C aparece como 106,5 e como 105,5

São duas formas de contar as sequências que já vinham de 2005, com os mesmos dados. Na série completa, de 1970 a 2025, a sequência que começou em 2005 conta inteira em 2006, e a média do Brasil em 2006–2025 é de 106,5 noites. Nas análises que tratam 2006–2025 como um período isolado, a série começa em 1º de janeiro de 2006, a sequência é cortada ali, e a média é de 105,5.

| Contagem | Brasil, 2006–2025 | Tabelas |
|---|---|---|
| Série completa | 106,54 | `medias_por_morador.csv`, `permutacao_series_anuais.csv` |
| Período isolado | 105,55 | `permutacao_excesso.csv`, `decomposicao_cenarios.csv`, `sensibilidade_24_dias.csv`, `aquecimento_uniforme_regioes.csv`, `aquecimento_uniforme_municipios.csv` |

A diferença está toda em 2006: 19,8 noites naquele ano, ou 0,99 na média de 20 anos. `ordem_dos_dias_media_nacional.csv` também começa em 1º de janeiro de 2006 e vai até 2023. A 25 °C, as duas contagens dão o mesmo resultado nas médias nacional e regionais. O registro diário começa em 1970, e por isso as sequências daquele ano não têm parte anterior: com o mesmo corte nos dois períodos, a comparação é de 90,0 para 105,5.

## O excesso cresce e a razão com o acaso cai

As duas medidas partem dos mesmos números. A 25 °C, na média do Brasil, as noites em sequências de dez ou mais passam de 0,23 para 2,16, e as esperadas ao acaso, de 0,08 para 1,20. O excesso sobe de 0,16 para 0,96, e a razão cai de 3,0 para 1,8. Isso acontece porque a base ao acaso cresce mais depressa que o excesso quando a frequência aumenta. Só com a frequência do período recente, a razão já vai a 1,9.

| Brasil, ordem dos dias do ERA5-Land | 1970–1989 | 2006–2025 | Mudança |
|---|---|---|---|
| Sequências de 5 ou mais | 2,6 (2,3 a 3,4) | 1,6 (1,5 a 1,8) | −1,0 (−1,8 a −0,6) |
| 7 ou mais | 2,9 (2,3 a 4,0) | 1,7 (1,6 a 2,0) | −1,2 (−2,2 a −0,5) |
| 10 ou mais | 3,0 (2,0 a 5,1) | 1,8 (1,7 a 2,1) | −1,2 (−3,3 a −0,1) |
| 14 ou mais | 2,2 (1,5 a 6,8) | 1,9 (1,7 a 2,3) | −0,4 (−5,0 a 0,6) |

O intervalo da mudança inclui zero nas sequências de 14 ou mais. Sem Manaus, inclui zero também nas de 10 ou mais, por pouco: −1,2 (−3,7 a 0,1). Com a ordem dos dias do BR-DWGD, a queda nas de 10 ou mais é de 0,7 (0,2 a 1,5), e de 0,8 (0,2 a 1,6) sem Manaus. A estimativa vem de todas as células habitadas, e o intervalo, das réplicas, que juntam as células em classes de 0,2 °C. A tabela deixa de fora as linhas em que se esperam menos de 0,01 noite em 1970–1989.

## Leitura dos intervalos

Os intervalos vêm de sorteios de blocos de quatro anos. Nas estações e nos aeroportos, os locais também são sorteados, em caixas de 5°. A 25 °C, cada réplica refaz a decomposição inteira. As três partes têm intervalo próprio, e as medidas são correlacionadas entre si. Os intervalos de `decomposicao_tres_fatores.csv` saem das réplicas em `replicas/` com `a3_permutacao_decomposicao.py`. `sensibilidade_24_dias.csv` traz só estimativas pontuais.

### A maior sequência no Norte sem Manaus, da versão 2.2 para a 2.3

A mudança do excesso da maior sequência a 25 °C tem intervalo bem mais estreito na 2.3. A causa está na base ao acaso dessa medida, a única que vem de séries embaralhadas. Na 2.2, a correção de Manaus usou embaralhamentos diferentes dos do resto do país, e a diferença entre eles entrou nos intervalos das médias que incluem o Norte. Na 2.3, os embaralhamentos são os mesmos para todos os municípios.

| Norte sem Manaus | Versão 2.2 | Dados da 2.2 com os embaralhamentos da 2.3 | Versão 2.3 |
|---|---|---|---|
| Ordem dos dias do BR-DWGD | 0,51 (−0,10 a 1,07) | 0,32 a 0,70 | 0,51 (0,32 a 0,70) |
| Ordem dos dias do ERA5-Land | 0,77 (0,21 a 1,33) | 0,48 a 1,07 | 0,79 (0,49 a 1,11) |

Nas réplicas com a ordem do BR-DWGD, a maior sequência observada é a mesma nas duas versões (correlação de 1,000). As sequências de 5, 7, 10 e 14 noites ou mais têm base exata, sem embaralhamento, e com essa ordem os limites da mudança delas variam no máximo 0,001. Na linha do ERA5-Land, as 400 réplicas foram refeitas com os dados da 2.2. Na do BR-DWGD, foi trocada só a base ao acaso.

O intervalo novo depende pouco do embaralhamento. Com outros quatro, refeitos do começo por `a8_verificacao_norte_sem_manaus.py`, o limite inferior fica entre 0,31 e 0,32 e o superior entre 0,69 e 0,70 na ordem do BR-DWGD, e entre 0,50 e 0,51 e entre 1,08 e 1,10 na do ERA5-Land. Todos os números estão em `verificacao_bootstrap_norte_sem_manaus.csv`.

No Centro-Oeste, no Sudeste e no Sul, as estações têm poucas noites em sequências longas a 25 °C, e as razões de `auditoria_razoes_de_duracao.csv` variam muito. A coluna da duração média mostra onde isso acontece.
