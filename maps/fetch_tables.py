"""The tables that come from query services, into maps/raw (git-ignored). Skips what is there.
The Census key is read from CENSUS_API_KEY in the environment and never written or printed."""
import json, os, sys, time, urllib.parse, urllib.request, urllib.error, concurrent.futures as cf
from pathlib import Path
R=Path(__file__).resolve().parent/'raw'
def get(u,tries=4):
    for i in range(tries):
        try: return json.load(urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'Mozilla/5.0'}),timeout=120))
        except Exception as e: err=type(e).__name__+' '+str(getattr(e,'code','')); time.sleep(3*(i+1))
    raise RuntimeError(err)            # the address is left out: it can hold the key
def save(name,f):
    p=R/name
    if p.exists(): return f'{name} there'
    try: d=f()
    except Exception as e: return f'{name} FAILED {e}'
    p.parent.mkdir(parents=True,exist_ok=True); p.write_text(json.dumps(d)); return f'{name} {p.stat().st_size/1e6:.2f} MB'
I='https://servicodados.ibge.gov.br/api/v3/agregados'
J=[]
for uf,cats in((31,'2711,2702,2696,2713,2708'),(41,'2711,2713')):      # maize, beans, sugar cane, soy, manioc are named by the reply
    for y in range(2005,2025,5):
        ys='|'.join(map(str,range(y,y+5)))
        J.append((f'ibge/yield_{uf}_{y}.json',lambda uf=uf,cats=cats,ys=ys: get(f'{I}/1612/periodos/{ys}/variaveis/112?localidades=N6[N3[{uf}]]&classificacao=81[{cats}]')))
for uf in(29,35): J.append((f'ibge/gdp_{uf}.json',lambda uf=uf: get(f'{I}/5938/periodos/2010|2011|2012|2019|2020|2021/variaveis/498|513|517|6575|525?localidades=N6[N3[{uf}]]')))
E='https://ec.europa.eu/eurostat/api/dissemination/statistics/1.0/data/demo_r_mwk3_ts'
for y in range(2010,2020): J.append((f'eurostat/deaths_{y}.json',lambda y=y: get(E+'?sex=T&geoLevel=nuts3&sinceTimePeriod=%d-W01&untilTimePeriod=%d-W52'%(y,y))))
soc=lambda b,**k: b+'?'+urllib.parse.urlencode({'$'+a:v for a,v in k.items()},quote_via=urllib.parse.quote)
W="{d} between '2023-01-01T00:00:00' and '2023-12-31T23:59:59'"
C='https://data.cityofchicago.org/resource/'; N='https://data.cityofnewyork.us/resource/'
J+=[('city/chi_crime.json',lambda: get(soc(C+'ijzp-q8t2.json',select='beat,primary_type,date_trunc_ymd(date) as day,count(*) as n',where=W.format(d='date'),group='beat,primary_type,day',limit=500000))),
    ('city/chi_311.json',lambda: get(soc(C+'v6vf-nfxy.json',select='police_beat,sr_type,date_trunc_ymd(created_date) as day,count(*) as n',where=W.format(d='created_date')+" and duplicate=false and sr_type!='311 INFORMATION ONLY CALL'",group='police_beat,sr_type,day',limit=1000000)))]
for m in range(1,13):
    hi=f'2024-01-01' if m==12 else f'2023-{m+1:02d}-01'
    J.append((f'city/nyc_311_{m:02d}.json',lambda m=m,hi=hi: get(soc(N+'erm2-nwe9.json',select='incident_zip,agency,date_trunc_ymd(created_date) as day,count(*) as n',where=f"created_date >= '2023-{m:02d}-01' and created_date < '{hi}'",group='incident_zip,agency,day',limit=500000))))
V=['B19013_001','B01002_001','B01003_001','B15003_001','B15003_022','B15003_023','B15003_024','B15003_025','B25003_001','B25003_003','B25064_001','B25077_001']
k=os.environ.get('CENSUS_API_KEY','')
for y in(2014,2019):
    for st,co,n in(('04','013','maricopa'),('42','017,029,045,091,101','philadelphia')):
        q=f'https://api.census.gov/data/{y}/acs/acs5?get='+','.join(v+s for v in V for s in'EM')+f'&for=tract:*&in=state:{st}%20county:{co}&key={k}'
        J.append((f'acs/{n}_{y}.json',(lambda q=q: get(q,2)) if k else (lambda: (_ for _ in()).throw(RuntimeError('no key')))))
if __name__=='__main__':
    with cf.ThreadPoolExecutor(6) as ex: print('\n'.join(ex.map(lambda j: save(*j),J)))
