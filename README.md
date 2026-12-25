# Noites quentes nos municípios do Brasil, 1970 a 2050

Quantas noites por ano a temperatura não cai abaixo de 20 °C e de 25 °C em cada município brasileiro, e quantas delas vêm seguidas. O observado vai de 1970 a 2025, e a projeção, de 2030 a 2050, com 12 modelos e quatro cenários do IPCC. Os valores são ponderados por onde as pessoas moram e trazem o nível de confiança de cada cidade.

- Painel do Brasil: https://leorossatto-creator.github.io/noites_quentes/brasil.html
- Painel de São Paulo: https://leorossatto-creator.github.io/noites_quentes/

Autor: Leonardo Rossatto Queiroz, doutor em Ciência do Sistema Terrestre (INPE), ORCID [0000-0003-4639-8344](https://orcid.org/0000-0003-4639-8344).

## O que há aqui

| Pasta ou arquivo | Conteúdo |
|---|---|
| `brasil.html`, `index.html`, `brasil/` | Os dois painéis e os dados de cada estado |
| `dados/` | 18 tabelas CSV. O significado de cada campo está em [`dados/DICIONARIO.md`](dados/DICIONARIO.md) |
| `codigo/` | Programas que geram a referência, as contagens, a confiança e as tabelas |
| `CITATION.cff` | Como citar |

## Método

A referência diária é o ERA5-Land por município, ajustado por quantis ao nível do BR-DWGD, com dados de 2009 a março de 2024. Cada município é dividido em células de 0,1° (cerca de 11 km), com um desvio mensal próprio, e a contagem de cada célula recebe o peso dos seus moradores no Censo 2022.

As projeções usam a mínima diária do NEX-GDDP-CMIP6. A correção é um mapeamento de quantis que preserva a mudança projetada por cada modelo, por mês e município, calibrado em 1996–2025. Os quantis corrigidos são postos em ordem crescente. O total de noites e as sequências saem da mesma máscara diária, com as mesmas células e a mesma precisão. Cada ano-alvo é a média de 20 anos, e o valor é a mediana dos 12 modelos.

As sequências são calculadas de duas formas. Em M2, mostrada no painel, a ordem dos dias é a observada em 1996–2025, com o aquecimento de cada modelo. Em M1, é a ordem dos dias do próprio modelo. As tabelas trazem as duas.

## Limites

O teste em período separado é uma reconstrução condicional à referência, porque o ajuste do ERA5-Land usa dados que fazem parte do período avaliado. Em 25 °C, o erro se concentra no Norte: os modelos preveem 41 noites por morador em 1996–2025, e a referência tem 34. Ilhas de calor, praias estreitas e fundos de vale ficam abaixo da resolução. A distribuição da população é a de 2022 em todos os anos. O nível de confiança de cada município está no painel e em `dados/brasil_confianca.csv`.

## Código

| Programa | Lê | Grava |
|---|---|---|
| `baixar/modelos_nasa.py` | `arquivos_nasa.json`, a lista dos 2.748 arquivos do NEX-GDDP-CMIP6 | `nexbr/`, mínima diária de cada modelo no recorte do Brasil |
| `baixar/estacoes_automaticas.py` | Arquivos horários do INMET | Mínima diária das estações automáticas |
| `cadernos/preparacao.ipynb` | Bases originais | `era_mean.npy`, `br_mean.npy`, `cel_br.npz`, `projbr_in.npz`, `SS.pkl` e `est_br.npz` |
| `1_referencia.py` | `era_mean.npy`, `br_mean.npy`, `cel_br.npz` | `RB.npy`, a referência diária, e os quantis dela |
| `2_noites_quentes.py` | `RB.npy`, `cel_br.npz`, `projbr_in.npz`, `nexbr/` | Contagens observadas e de cada modelo, em M1 e M2 |
| `3_confianca.py` | Saídas do passo 2 e estações | `confianca.npz` |
| `4_tabelas.py` | Saídas dos passos 2 e 3 | As tabelas de `dados/` |

```
cd codigo
pip install -r requirements.txt
python 1_referencia.py PASTA PASTA
python 2_noites_quentes.py PASTA OBS 2
python 2_noites_quentes.py PASTA GFDL-ESM4,MPI-ESM1-2-HR,MRI-ESM2-0,MIROC6,ACCESS-ESM1-5,CNRM-ESM2-1,GISS-E2-1-G,CMCC-ESM2,NorESM2-LM,BCC-CSM2-MR,FGOALS-g3,ACCESS-CM2 2
python 3_confianca.py PASTA
python 4_tabelas.py PASTA ../dados PASTA_SAIDA
```

Conferência em 25/12/2026, a partir das entradas guardadas: a referência, as contagens observadas e um dos modelos (NorESM2-LM) saíram iguais aos usados na publicação, e as 16 tabelas calculadas saíram idênticas às de `dados/`. As duas tabelas de conferência com estações são copiadas e vêm das células do estudo.

O caderno de preparação é o registro das células que montaram as entradas, sem execução direta de ponta a ponta. As bases originais somam dezenas de gigabytes e ficam nos endereços da lista de fontes. A montagem das páginas HTML fica fora desta pasta.

## Fontes

| Base | Endereço |
|---|---|
| ERA5-Land por município | Zenodo [10036211](https://doi.org/10.5281/zenodo.10036211) (1950–2022), [10947952](https://doi.org/10.5281/zenodo.10947952) (2023), [15748125](https://doi.org/10.5281/zenodo.15748125) (2024) e [18257037](https://doi.org/10.5281/zenodo.18257037) (2025) |
| BR-DWGD 3.2.3 por município | Zenodo [13906834](https://doi.org/10.5281/zenodo.13906834), a partir de Xavier et al. (2022), [10.1002/joc.7731](https://doi.org/10.1002/joc.7731) |
| Grade de 0,1° derivada do BR-DWGD | ClimExt-Brazil, Zenodo [15775332](https://doi.org/10.5281/zenodo.15775332) |
| Modelos climáticos | NEX-GDDP-CMIP6, NASA (NCCS THREDDS) |
| Estações do INMET | Zenodo [19964979](https://doi.org/10.5281/zenodo.19964979) (automáticas) e [17634937](https://doi.org/10.5281/zenodo.17634937) (convencionais) |
| População e malha municipal | IBGE, grade estatística de 1 km do Censo 2022 e malha de 2025 |
| Aquecimento global e sensibilidade dos modelos | IPCC AR6 WGI e Hausfather et al. (2022), Zenodo [6476375](https://doi.org/10.5281/zenodo.6476375) |

## Versões

**2.1** (25/12/2026). Os quantis corrigidos passam a ser postos em ordem crescente, no lugar de um máximo acumulado que empurrava as projeções para cima. Total e sequências usam a mesma máscara diária. As tabelas de sequência ganham o método e a cronologia, e a leitura com a ordem dos modelos entra em arquivo próprio. Código, README e dicionário de dados passam a acompanhar o repositório. DOI [10.5281/zenodo.25638687](https://doi.org/10.5281/zenodo.25638687).

**2.0** (25/12/2026). Brasil inteiro, limiar de 25 °C, noites seguidas e nível de confiança por município. DOI [10.5281/zenodo.25633122](https://doi.org/10.5281/zenodo.25633122).

## Como citar

QUEIROZ, Leonardo Rossatto. **Noites quentes nos municípios do Brasil, 1970 a 2050**. Versão 2.1. Zenodo, 2026. DOI: [10.5281/zenodo.25638687](https://doi.org/10.5281/zenodo.25638687).

Para citar o trabalho sem fixar a versão, use [10.5281/zenodo.25633121](https://doi.org/10.5281/zenodo.25633121), que leva sempre à mais recente.

Licença [CC BY 4.0](LICENSE).
