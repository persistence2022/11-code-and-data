from pathlib import Path
import csv,hashlib,json,math,statistics

NAN=float('nan')
def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for chunk in iter(lambda:f.read(1024**2),b''):h.update(chunk)
    return h.hexdigest()
def read_json(path):return json.loads(Path(path).read_text(encoding='utf-8-sig'))
def read_csv(path):
    with Path(path).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def num(x):return NAN if x is None or str(x).strip()=='' else float(x)
def boolean(x):
    if isinstance(x,bool):return x
    s=str(x).lower()
    if s in ('1','true'):return True
    if s in ('0','false'):return False
    raise ValueError(f'Not a Boolean: {x}')
def finite(x):return math.isfinite(num(x))
def mean(x):
    x=list(x);return math.fsum(x)/len(x) if x else NAN
def median(x):
    x=list(x);return statistics.median(x) if x else NAN
def div(a,b):return a/b if b else NAN
def quantile(x,p):
    x=sorted(x);position=(len(x)-1)*p;a=math.floor(position);b=math.ceil(position)
    return x[a]+(position-a)*(x[b]-x[a])
def paired_interval(delta,draws):
    if not all(math.isfinite(x) for x in delta):return NAN,NAN,NAN
    boot=[mean(delta[j] for j in draw) for draw in draws]
    return mean(delta),quantile(boot,.025),quantile(boot,.975)

class Audit:
    def __init__(self):self.checks=0;self.files={}
    def check(self,condition,message):
        self.checks+=1
        if not condition:raise AssertionError(message)
    def equal(self,actual,expected,message,atol=1e-8,rtol=5e-12):
        if isinstance(expected,bool):return self.check(boolean(actual)==expected,message)
        if isinstance(expected,str):return self.check(str(actual)==expected,message)
        a=num(actual);e=num(expected)
        self.check((math.isnan(a) and math.isnan(e)) or (math.isfinite(a) and math.isfinite(e) and abs(a-e)<=atol+rtol*abs(e)),f'{message}: actual={a}, expected={e}')
    def bind(self,path):
        p=Path(path).resolve();s=str(p)
        if s not in self.files:self.files[s]={'Path':s,'SHA256':sha(p),'Bytes':p.stat().st_size}
        return self.files[s]['SHA256']
    def csv(self,path):self.bind(path);return read_csv(path)
    def json(self,path):self.bind(path);return read_json(path)
    def index(self,rows,fields):
        d={}
        for row in rows:
            key=tuple(str(row[f]) for f in fields);self.check(key not in d,f'Duplicate row {key}');d[key]=row
        return d
    def row(self,row,expected,label):
        for k,v in expected.items():self.equal(row[k],v,label+'.'+k)

def load_draws(audit,folder,configuration_sha):
    folder=Path(folder);r=audit.json(folder/'report.json');audit.check(r['Pass'] and r['ImplementationOnly'],'Bootstrap draw contract')
    audit.equal(r['ConfigurationSHA256'],configuration_sha,'Bootstrap configuration identity')
    audit.equal(r['SourceSHA256'],audit.bind(Path(__file__).parent.parent/'Core/export_audit_draws.m'),'Bootstrap helper source identity')
    audit.equal(r['Seed'],2026101804,'Bootstrap seed');audit.equal(r['Replicates'],2000,'Bootstrap B')
    result={};files={f['Name']:f['SHA256'] for f in r['Files']}
    for n,stem in [(20,'seed_draws.csv'),(16,'family_draws.csv')]:
        path=folder/stem;audit.equal(audit.bind(path),files[stem],'Bootstrap file identity')
        with path.open(encoding='utf-8-sig',newline='') as f:rows=[[int(x)-1 for x in row] for row in csv.reader(f)]
        audit.check(len(rows)==n and all(len(row)==2000 for row in rows),'Bootstrap matrix dimensions')
        audit.check(all(0<=x<n for row in rows for x in row),'Bootstrap index range')
        result[n]=[[rows[i][j] for i in range(n)] for j in range(2000)]
    return result
