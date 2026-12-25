"""Mínima diária dos aeroportos brasileiros, do Global Surface Summary of the Day (NOAA/NCEI), 1970-2025.

Uso: python aeroportos_noaa.py PASTA

Lê    isd-history.csv, a lista de estações da NOAA (https://www.ncei.noaa.gov/pub/data/noaa/isd-history.csv), salva na PASTA
Grava PASTA/gsod/, um arquivo por aeroporto e ano, e gsod.pkl, com uma linha por aeroporto e dia:
      c        mínima em °C                          n        número de observações do dia
      est      '*' quando a mínima vem das observações horárias       inteiro  mínima em grau inteiro, como nas mensagens de aviação"""
import urllib.request, urllib.error, io, pathlib, time, sys, pandas as pd, numpy as np
from concurrent.futures import ThreadPoolExecutor

C = pathlib.Path(sys.argv[1]); D = C / 'gsod'; D.mkdir(exist_ok=True); h = pd.read_csv(C / 'isd-history.csv', dtype=str).rename(columns={'STATION NAME': 'STATION_NAME'}); a = h[(h.CTRY == 'BR') & h.ICAO.fillna('').str.startswith('SB')]
ALVO = [(r.USAF + r.WBAN, y) for r in a.itertuples() for y in range(max(1970, int(r.BEGIN[:4])), min(2025, int(r.END[:4])) + 1)]
CAMPOS = ['DATE', 'LATITUDE', 'LONGITUDE', 'NAME', 'TEMP_ATTRIBUTES', 'MIN', 'MIN_ATTRIBUTES']


def um(t):
    i, y = t; f, vazio = D / f'{i}_{y}.csv.gz', D / f'{i}_{y}.404'
    if f.exists() or vazio.exists(): return 'já baixado'
    for k in range(4):
        try:
            b = urllib.request.urlopen(f'https://www.ncei.noaa.gov/data/global-summary-of-the-day/access/{y}/{i}.csv', timeout=60).read(); pd.read_csv(io.BytesIO(b), dtype=str, usecols=CAMPOS).to_csv(f, index=False); return 'baixado'
        except urllib.error.HTTPError as e:
            if e.code == 404: vazio.touch(); return 'sem arquivo'
            if e.code in (401, 403): return 'recusado'
        except Exception: pass
        time.sleep(5 * (k + 1))
    return 'falhou'


with ThreadPoolExecutor(5) as ex: print(pd.Series(list(ex.map(um, ALVO))).value_counts().to_dict())
L = [pd.read_csv(f, dtype=str).assign(id=f.name[:11]) for f in sorted(D.glob('*.csv.gz'))]; G = pd.concat([x for x in L if len(x)], ignore_index=True)
G['F'] = pd.to_numeric(G.MIN, errors='coerce'); G.loc[G.F > 200, 'F'] = np.nan; G['n'] = pd.to_numeric(G.TEMP_ATTRIBUTES, errors='coerce'); G['est'] = G.MIN_ATTRIBUTES.fillna('').str.strip(); G['c'] = (G.F - 32) / 1.8; G['inteiro'] = np.abs(G.c - G.c.round()) < .035
G['data'] = pd.to_datetime(G.DATE); G['ano'] = G.data.dt.year; G.to_pickle(C / 'gsod.pkl'); print(len(G), 'dias de', G.id.nunique(), 'aeroportos')
