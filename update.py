import json,gzip,base64,time,datetime as D,urllib.request as U,urllib.error,numpy as np,eccodes as ec
from concurrent.futures import ThreadPoolExecutor
B='https://storage.googleapis.com/ecmwf-open-data/'
def get(p,rng=None):
    for i in range(4):
        try: return U.urlopen(U.Request(B+p,headers={'Range':'bytes=%d-%d'%rng} if rng else {}),timeout=60).read()
        except urllib.error.HTTPError as e:
            if e.code==404 or i==3: raise
        except Exception:
            if i==3: raise
        time.sleep(2)
name=lambda t,s:f'{t:%Y%m%d}/{t:%H}z/ifs/0p25/oper/{t:%Y%m%d%H}0000-{s}h-oper-fc'
now=D.datetime.now(D.timezone.utc);t=now.replace(hour=now.hour//12*12,minute=0,second=0,microsecond=0)
for _ in range(6):
    try: get(name(t,240)+'.index');break
    except urllib.error.HTTPError: t-=D.timedelta(hours=12)
else: raise SystemExit('No complete ECMWF run found')
S=list(range(0,241,6));ec_units={}
def field(a):
    s,v=a
    for l in get(name(t,s)+'.index').decode().splitlines():
        r=json.loads(l)
        if r['param']==v and r['levtype']=='sfc':
            h=ec.codes_new_from_message(get(name(t,s)+'.grib2',(r['_offset'],r['_offset']+r['_length']-1)))
            x=ec.codes_get_values(h).reshape(721,1440);w=ec.codes_get(h,'longitudeOfFirstGridPointInDegrees')
            la=ec.codes_get(h,'latitudeOfFirstGridPointInDegrees');ec_units[v]=ec.codes_get(h,'units');ec.codes_release(h)
            assert la==90 and w in(180,-180,0),(la,w)
            if v!='msl': x=x*{'m':1000,'m of water equivalent':1000,'kg m**-2':1}[ec_units[v]]
            if w==0: x=np.roll(x,720,axis=1)
            return x[4:716].reshape(89,8,180,8).mean((1,3))
    if s==0 and v!='msl': return np.zeros((89,180))
    raise SystemExit(f'{v} missing at step {s}')
with ThreadPoolExecutor(12) as e:
    p=np.array(list(e.map(field,[(s,'msl') for s in S])))/100
    a=np.array(list(e.map(field,[(s,'tp') for s in S])))
    f=np.array(list(e.map(field,[(s,'sf') for s in S])))
def rate(a):
    d=np.maximum(np.diff(a,axis=0),0)/6
    return np.concatenate([d[:1],(d[1:]+d[:-1])/2,d[-1:]])
r=rate(a);sn=np.minimum(rate(f),r);r=r-sn
assert 880<p.min()<p.max()<1100 and 0<r.max()<60 and 0<sn.max()<30,(p.min(),p.max(),r.max(),sn.max())
lat=88.125-2*np.arange(89);k=abs(lat)<=78
P=np.clip(np.round((p[:,k]-930)*2),0,255).astype('u1')
def root(x):
    x=np.clip(np.round(np.sqrt(np.maximum(x[:,k],0))*80),0,255).astype('u1');x[x<14]=0;return x
def diff(a):
    b=a.copy();b[1:]=a[1:]-a[:-1];c=b.copy();c[:,:,1:]=b[:,:,1:]-b[:,:,:-1];return c.tobytes()
json.dump(dict(source='ECMWF open data (CC BY 4.0), IFS high-resolution forecast: sea level pressure, rainfall and snowfall, 2 degree means',start=f'{t:%Y-%m-%dT%H:00:00Z}',hours=6,frames=len(S),rows=int(k.sum()),cols=180,lat0=float(lat[k][0]),lon0=-179.125,step=2,encoding='gzip+base64; uint8 [p,rain,snow][frame][row][col], differenced in column then frame; hPa=930+p/2; mm/h of water=(value/80)^2',data=base64.b64encode(gzip.compress(diff(P)+diff(root(r))+diff(root(sn)),9,mtime=0)).decode()),open('storms.json','w'))
print('run',t,'pressure',p.min().round(),p.max().round(),'max mm/h',r.max().round(1),'snow',sn.max().round(1),ec_units)
