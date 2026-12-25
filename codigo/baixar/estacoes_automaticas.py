
import sys,pathlib,numpy as np,pandas as pd,pyarrow.csv as pv,gzip,time
from concurrent.futures import ProcessPoolExecutor
C=pathlib.Path(sys.argv[1]); D0=np.datetime64('1970-01-01'); NE=20454
def one(p):
    h=gzip.open(p,'rt').readline()
    if 'TEMP_MIN_C' not in h: return p.name,'',np.nan,np.nan,np.full(NE,np.nan,'f4')
    try:
        t=pv.read_csv(gzip.open(p),convert_options=pv.ConvertOptions(include_columns=['DATAHORA','STATION_CODE','LAT','LON','TEMP_MIN_C'],column_types={'TEMP_MIN_C':'float64'},null_values=['','NA','nan','NaN','NULL'],strings_can_be_null=True)).to_pandas()
    except Exception:
        t=pd.read_csv(p,usecols=['DATAHORA','STATION_CODE','LAT','LON','TEMP_MIN_C'])
    t['DATAHORA']=pd.to_datetime(t.DATAHORA); d=t.drop_duplicates('DATAHORA').set_index('DATAHORA').sort_index()
    v=pd.to_numeric(d.TEMP_MIN_C,errors='coerce'); v=v.where(v.between(-12,38)); med=v.rolling(5,center=True,min_periods=3).median(); v=v.where((v-med).abs()<=8)
    k=(v.index+pd.Timedelta(hours=-1)).floor('D'); gk=v.groupby(k); a=gk.min(); n=gk.count(); hr=v.index.hour; night=v[(hr>=3)&(hr<=11)]; nn=night.groupby(night.index.floor('D')).count()
    a=a.where((n>=20)&(nn.reindex(a.index).fillna(0)>=8)); x=np.full(NE,np.nan,'f4'); i=(a.index.values.astype('datetime64[D]')-D0).astype(int); s=(i>=0)&(i<NE); x[i[s]]=a.values[s]
    return p.name,str(d.STATION_CODE.iloc[0]),float(d.LAT.median()),float(d.LON.median()),x
if __name__=='__main__':
    fs=sorted(list((C/'inmet_auto_br').glob('*.gz'))+list((C/'inmet_auto').glob('*.gz'))); R=[]; t0=time.time()
    with ProcessPoolExecutor(2) as ex:
        for k,r in enumerate(ex.map(one,fs,chunksize=4)):
            R.append(r)
            if k%50==0: print(k,round(time.time()-t0),flush=True)
    np.savez(C/'auto_br.npz',nome=[r[0] for r in R],cod=[r[1] for r in R],lat=[r[2] for r in R],lon=[r[3] for r in R],X=np.stack([r[4] for r in R])); print('FIM',len(R),round(time.time()-t0),flush=True)
