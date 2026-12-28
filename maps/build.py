"""The 18 real maps, each as two measurements of the same places, maps/built/NAME.m0.json.gz and .m1.json.gz.

Rules, fixed before any solver ran on these maps:
  - land on the sea map and districts of countries that do not report weekly deaths are not places of those maps
  - a value that is a share is a share of the place's own total; categories under 3% of the map's total are left out
  - an attribute missing in more than 10% of places is left out; then a place missing any value in either measurement is left out
  - then the largest connected piece is kept; if it has under 150 places, pieces are first joined to it at the closest pair of places
  - each attribute is centred and scaled to standard deviation 1 within each measurement
  - weights are population where the source has it, else 1
"""
import collections, csv, datetime as dt, gzip, json, math, sys
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
ROOT=Path(__file__).resolve().parent; R=ROOT/'raw'; O=ROOT/'built'; NA=float('nan')
J=lambda f: json.load(open(R/f))
def num(s):
    try: return float(s)
    except (TypeError,ValueError): return NA
def base(name):
    rows=list(csv.DictReader(open(R/f'mid/{name}.csv'))); e=np.loadtxt(R/f'mid/{name}.edges',dtype=int).reshape(-1,2)-1
    return rows,np.unique(np.sort(e,axis=1),axis=0)
def shares(cnt,ids,least):
    """cnt[w][id][category]; shares of each place's total, for categories of 3% or more of the map's total."""
    tot=collections.Counter(); [tot.update(c) for w in(0,1) for i in ids for c in[cnt[w].get(i,{})]]
    cats=sorted(c for c,v in tot.items() if v>=.03*sum(tot.values())); X=[]
    for w in(0,1):
        X.append(np.array([[cnt[w].get(i,{}).get(c,0)/s if (s:=sum(cnt[w].get(i,{}).values()))>=least else NA for c in cats] for i in ids]))
    return X,cats
LOG=[]
def put(name,rows,e,X,attrs,kind,w=None,coords=None):
    X=[np.asarray(x,float).copy() for x in X]; n0=len(X[0]); ok=[a for a in range(len(attrs)) if max(np.isnan(x[:,a]).mean() for x in X)<=.10]
    out=[attrs[a] for a in range(len(attrs)) if a not in ok]; X=[x[:,ok] for x in X]; attrs=[attrs[a] for a in ok]
    good=~np.isnan(X[0]).any(1)&~np.isnan(X[1]).any(1)
    if w is not None: w=np.asarray(w,float); good&=np.isfinite(w)&(w>0)
    f=e[good[e].all(1)]; lab=connected_components(coo_matrix((np.ones(len(f)),(f[:,0],f[:,1])),shape=(n0,n0)),directed=False)[1]
    c=np.array([[float(r['px']),float(r['py'])] for r in rows]) if coords is None else coords; joined=0
    while np.bincount(lab[good]).max()<150 and len(set(lab[good]))>1:       # only New York, split by its rivers
        big=np.bincount(lab[good]).argmax(); a=np.flatnonzero(good&(lab==big)); b=np.flatnonzero(good&(lab!=big))
        D=((c[a][:,None]-c[b][None])**2).sum(2); i,j=np.unravel_index(D.argmin(),D.shape); e=np.vstack([e,sorted((a[i],b[j]))]); lab[lab==lab[b[j]]]=big; joined+=1
    big=np.bincount(lab[good]).argmax(); keep=good&(lab==big); new=np.cumsum(keep)-1; f=new[e[keep[e].all(1)]]
    Z=[]
    for x in X: x=x[keep]; s=x.std(0); assert (s>0).all(),(name,attrs,s); Z.append((x-x.mean(0))/s)
    r=[float(np.corrcoef(Z[0][:,a],Z[1][:,a])[0,1]) for a in range(len(attrs))]
    for m in(0,1):
        d={'map':name,'n':int(keep.sum()),'edges':f.tolist(),'x':Z[m].round(6).tolist(),'w':None if w is None else w[keep].tolist(),'coords':c[keep].round(5).tolist(),'type':kind,'attributes':attrs}
        with gzip.GzipFile(O/f'{name}.m{m}.json.gz','wb',mtime=0) as g: g.write(json.dumps(d,ensure_ascii=False).encode())
    L={'map':name,'type':kind,'n':int(keep.sum()),'edges':len(f),'missing':int((~good).sum()),'cut off':int(good.sum()-keep.sum()),'joined':joined,'attributes':attrs,'left out':out,'population':w is not None,'agreement':round(float(np.mean(r)),3),'lowest':round(min(r),3)}
    LOG.append(L); print({k:v for k,v in L.items() if k!='attributes'},len(attrs),flush=True)
def climate():
    rows=list(csv.DictReader(open(R/'mid/us_election.csv'))); rows,e=base('us_election')
    st={}                       # nClimDiv has its own state numbers, in alphabetical order of the 48 states
    fips=[1,4,5,6,8,9,10,12,13,16,17,18,19,20,21,22,23,24,25,26,27,28,29,30,31,32,33,34,35,36,37,38,39,40,41,42,44,45,46,47,48,49,50,51,53,54,55,56]
    st={i+1:f for i,f in enumerate(fips)}; V={}
    for a,f in(('t','climdiv/tmpc.txt'),('p','climdiv/pcpn.txt')):
        for l in open(R/f):
            y=int(l[7:11]); s=int(l[:2])
            if 1991<=y<=2020 and s in st: V.setdefault(f'{st[s]:02d}{l[2:5]}',{})[a,y]=[float(q) for q in l[11:].split()]
    def half(i,h):
        v=V.get(i); return [NA]*24 if v is None else [float(np.mean([v[a,y][m] for y in range(1991,2021) if y%2==h])) for a in'tp' for m in range(12)]
    ids=[r['id'].zfill(5) for r in rows]; put('us-climate',rows,e,[[half(i,h) for i in ids] for h in(1,0)],[f'{a}{m+1}' for a in('temp','rain') for m in range(12)],'A')
def grid(name,f):
    rows=list(csv.DictReader(open(R/f'mid/{f}.grid.csv'))); a=np.array([[num(r[k]) for k in r] for r in rows]); a=a[~np.isnan(a[:,4:]).all(1)]; r,c=a[:,0].astype(int),a[:,1].astype(int); N=c.max(); at={(p,q):i for i,(p,q) in enumerate(zip(r,c))}
    e=np.array([sorted((i,at[t])) for (p,q),i in at.items() for t in((p,q%N+1),(p+1,q)) if t in at])      # the last column touches the first
    put(name,None,np.unique(e,axis=0),[a[:,4:16],a[:,16:28]],[f'month {m+1}' for m in range(12)],'A',coords=a[:,2:4])
def crops():
    for name,f,uf in(('mg-crops','br_mg',31),('pr-crops','br_pr',41)):
        rows,e=base(f); V=collections.defaultdict(dict); cats=[]
        for y in range(2005,2025,5):
            for r in J(f'ibge/yield_{uf}_{y}.json')[0]['resultados']:
                c=list(r['classificacoes'][0]['categoria'].values())[0]; cats+=[c]*(c not in cats)
                for s in r['series']: V[s['localidade']['id'],c].update({int(k):num(v) for k,v in s['serie'].items()})
        def half(i,c,h): v=[q for y,q in V[i,c].items() if y%2==h and q>0]; return float(np.mean(v)) if len(v)>=5 else NA     # of ten years
        put(name,rows,e,[[[half(r['id'],c,h) for c in cats] for r in rows] for h in(1,0)],cats,'A')
def gdp():
    for name,f,uf in(('ba-economy','br_ba',29),('sp-economy','br_sp',35)):
        rows,e=base(f); V=collections.defaultdict(dict)
        for v in J(f'ibge/gdp_{uf}.json'):
            for s in v['resultados'][0]['series']: V[s['localidade']['id'],v['id']]={int(k):num(q) for k,q in s['serie'].items()}
        P=[(2010,2011,2012),(2019,2020,2021)]; A=['513','517','6575','525']
        put(name,rows,e,[[[float(np.mean([V[r['id'],a][y]/sum(V[r['id'],b][y] for b in A) for y in p])) for a in A] for r in rows] for p in P],['farming','industry','services','government'],'B')
def deaths():
    rows,e=base('nuts3'); V={}
    for y in range(2010,2020):
        d=J(f'eurostat/deaths_{y}.json'); g=d['dimension']['geo']['category']['index']; t=d['dimension']['time']['category']['index']; T=len(t); inv={i:k for k,i in t.items()}
        for k,i in g.items(): V[k,y]=[d['value'].get(str(i*T+j),NA) for j in range(T) if int(inv[j][-2:])<=52]
    def half(i,h):
        q=[np.array(V[i,y],float).reshape(13,4).sum(1) for y in range(2010,2020) if y%2==h and (i,y) in V and len(V[i,y])==52]; q=[b/b.sum() for b in q if np.isfinite(b).all() and b.sum()>0]
        return np.mean(q,0) if len(q)>=2 else np.full(13,NA)
    on=np.array([any((r['id'],y) in V for y in range(2010,2020)) for r in rows]); new=np.cumsum(on)-1; e=new[e[on[e].all(1)]]; rows=[r for r,q in zip(rows,on) if q]
    put('eu-deaths',rows,e,[np.array([half(r['id'],h) for r in rows]) for h in(1,0)],[f'weeks {4*j+1}-{4*j+4}' for j in range(13)],'A')
def city():
    wk=lambda d: 1-dt.date.fromisoformat(d[:10]).isocalendar()[1]%2       # 0 for odd weeks
    rows,e=base('chi_beats')
    for name,f,b,k in(('chi-crime','chi_crime','beat','primary_type'),('chi-311','chi_311','police_beat','sr_type')):
        c=[collections.defaultdict(collections.Counter) for _ in(0,1)]
        for r in J(f'city/{f}.json'):
            if r.get(b) and r[k]!='Aircraft Noise Complaint': c[wk(r['day'])][r[b].zfill(4)][r[k]]+=int(r['n'])   # left out: 29% of all requests, all in one beat, the airport
        put(name,rows,e,*shares(c,[r['id'].zfill(4) for r in rows],50),'A')
    rows,e=base('nyc_zip'); z={q.strip():r['id'] for r in rows for q in (r['label']+','+r['zcta']).split(',')}; c=[collections.defaultdict(collections.Counter) for _ in(0,1)]
    for m in range(1,13):
        for r in J(f'city/nyc_311_{m:02d}.json'):
            if r.get('incident_zip') in z: c[wk(r['day'])][z[r['incident_zip']]][r['agency']]+=int(r['n'])
    pop={r['modzcta']:num(r['pop_est']) for r in (q['properties'] for q in J('shapes/nyc_zcta.geojson')['features'])}
    put('nyc-311',rows,e,*shares(c,[r['id'] for r in rows],50),'A',w=[pop[r['id']] for r in rows])
def geoda():
    rows,e=base('us_election'); ad=[num(r['PST045214'])*(1-num(r['AGE295214'])/100) for r in rows]
    put('us-election',rows,e,[[[num(r['Demvotes'+y])/(num(r['Demvotes'+y])+num(r['GOPvotes'+y])),num(r[t])/a if a>0 else NA] for r,a in zip(rows,ad)] for y,t in(('12','total_2012'),('16','total_2016'))],['democratic share','turnout'],'B',w=[num(r['PST045214']) for r in rows])
    rows,e=base('us_homicide'); v=['HR','RD','PS','UE','DV','MA','BLK']; put('us-homicide',rows,e,[[[num(r[a+y]) for a in v] for r in rows] for y in('80','90')],v,'B')
    rows,e=base('oaxaca'); v=['ppov','pepov','peduc','pheal','pss','pqdwel','pserv','pfood']; put('oaxaca-poverty',rows,e,[[[num(r[a+y]) for a in v] for r in rows] for y in('_10','_20')],v,'B')
def jobs():
    for name,s in(('cook','il'),('atlanta','ga')):
        rows,e=base(name); c=[collections.defaultdict(collections.Counter) for _ in(0,1)]
        for w,y in((0,2018),(1,2019)):
            for r in csv.DictReader(gzip.open(R/f'lodes/{s}_{y}.csv.gz','rt')):
                for k in range(1,21): c[w][r['w_geocode'][:11]][f'CNS{k:02d}']+=int(r[f'CNS{k:02d}'])
        put(name+'-jobs',rows,e,*shares(c,[r['id'] for r in rows],100),'B')
def acs():
    lg=lambda q: math.log(q) if q>0 else NA
    for name in('phoenix','philadelphia'):
        rows,e=base(name); X,W=[],[]
        for y in(2014,2019):
            a=J(f'acs/{ {"phoenix":"maricopa"}.get(name,name)}_{y}.json'); T={}
            for r in a[1:]:
                d=dict(zip(a[0],r)); g=lambda k: (lambda q: q if q>=0 else NA)(num(d[k+'_001E' if '_' not in k else k+'E'])); dv=lambda p,q: p/q if q>0 else NA
                T[d['state']+d['county']+d['tract']]=([lg(g('B19013')),g('B01002'),dv(sum(g(f'B15003_0{j}') for j in(22,23,24,25)),g('B15003')),dv(g('B25003_003'),g('B25003')),lg(g('B25064')),lg(g('B25077'))],g('B01003'))
            z=([NA]*6,NA); X.append([T.get(r['id'],z)[0] for r in rows]); W.append([T.get(r['id'],z)[1] for r in rows])
        put(name+'-census',rows,e,X,['log income','age','degree','renters','log rent','log home value'],'B',w=W[0])
if __name__=='__main__':
    O.mkdir(parents=True,exist_ok=True)
    for f in(climate,lambda:grid('sea-temperature','sst'),lambda:grid('global-rain','rain'),crops,gdp,deaths,city,geoda,jobs,acs): f()
    (O/'maps.json').write_text(json.dumps(LOG,indent=1,ensure_ascii=False)); print(len(LOG),'maps')
