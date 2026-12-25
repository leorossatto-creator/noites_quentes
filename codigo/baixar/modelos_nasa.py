
import json,sys,os,time,urllib.request,threading,pathlib,io
import numpy as np, netCDF4
from concurrent.futures import ThreadPoolExecutor
C=pathlib.Path(sys.argv[1]); J=json.load(open(C/'arquivos_nasa.json')); NT=int(sys.argv[2]); D=C/'nexbr'
st={'ok':0,'err':0}; T0=time.time(); lk=threading.Lock(); hl=threading.Lock(); L=open(C/'nexbr.log','a',buffering=1)
REFM=[None]
def one(j):
    m,x,y,p=j; f=D/f'{m}_{x}_{y}.npy'
    if f.exists(): return
    u='https://ds.nccs.nasa.gov/thredds/ncss/grid/'+p+'?var=tasmin&north=5.5&south=-34&west=-74&east=-34.5&horizStride=1&temporal=all&accept=netcdf4-classic'
    for k in range(14):
        try:
            b=urllib.request.urlopen(u,timeout=300).read()
            if len(b)<1000000 or b[:4]!=b'\x89HDF': raise IOError('curto %d %r'%(len(b),b[:80]))
            with hl:
                ds=netCDF4.Dataset('x',memory=b); a=np.ma.filled(ds['tasmin'][:],np.nan); la=np.array(ds['lat'][:]); lo=np.array(ds['lon'][:]); ds.close()
                mk=~np.isnan(a[0]); mf=D/f'mask_{m}.npz'
                if not mf.exists(): np.savez(mf,mask=mk,lat=la,lon=lo)
                M=np.load(mf)['mask']
                assert (M==mk).all() and a.shape[0] in (360,365,366), ('mascara',a.shape)
                v=np.round((a[:,M]-273.15)*100).astype('<i2')
            t=str(f)+'.part'
            with open(t,'wb') as h: np.save(h,v)
            os.rename(t,f)
            with lk:
                st['ok']+=1
                if st['ok']%25==0: L.write('%s ok=%d err=%d %.0fs\n'%(time.strftime('%H:%M:%S'),st['ok'],st['err'],time.time()-T0))
            return
        except Exception as e:
            if k in (0,3,8): L.write('%s %s %s\n'%(f.name,type(e).__name__,str(e)[:160]))
            time.sleep(min(60,4*(k+1)))
    with lk: st['err']+=1
    L.write('FALHOU '+f.name+'\n')
with ThreadPoolExecutor(NT) as ex: list(ex.map(one,J))
L.write('FIM %s\n'%st)
