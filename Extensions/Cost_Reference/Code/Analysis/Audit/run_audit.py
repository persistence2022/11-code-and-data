                                                                              
from pathlib import Path
import argparse,csv,datetime,json,sys,traceback
sys.dont_write_bytecode=True
from audit_common import Audit,sha
from audit_benchmark import audit_benchmark
from audit_transfer import audit_transfer

def execute(output):
    root=Path(__file__).resolve().parents[3];out=Path(output).resolve()
    if out.exists():raise FileExistsError(out)
    out.mkdir(parents=True);a=Audit();result={'Pass':False,'Scope':'Independent accepted-data and reporting arithmetic in the portable package; no new experiment','NewFESolves':0,'NewModelFits':0}
    try:
        manifest=a.json(root/'Verification/Analysis/data_manifest.json')
        for f in manifest['Files']:a.equal(a.bind(root/f['Path']),f['SHA256'],'Data identity')
        draws={}
        for n,stem in [(20,'seed_draws.csv'),(16,'family_draws.csv')]:
            p=root/'Data/Analysis/Bootstrap'/stem;a.bind(p)
            with p.open(encoding='utf-8-sig') as h:rr=[[int(v)-1 for v in row] for row in csv.reader(h)]
            a.check(len(rr)==n and all(len(row)==2000 for row in rr),'Index dimensions')
            a.check(all(0<=v<n for row in rr for v in row),'Index range')
            draws[n]=[[rr[i][j] for i in range(n)] for j in range(2000)]
        prep=root/'Data/Analysis/Prepared';search=root/'Results/Analysis/Search';transfer=root/'Results/Analysis/Transfer'
        summary,data=audit_benchmark(a,prep,search,draws);result.update(summary)
        designs=a.json(root/'Data/Analysis/designs.json');a.equal(len(designs),1152,'Design count')
        for i,d in enumerate(designs):
            for field,key in [('id','ids'),('family','families'),('topology','topology'),('connection_package','packages')]:a.equal(data[key][i],d[field],'Frozen design row '+field)
            a.equal(data['search'][i],d['partition']=='discovery','Family partition')
        summary,decomp=audit_transfer(a,prep,transfer,data,draws);result['Transfer']=summary
        with (out/'source_cost_decomposition.csv').open('w',newline='',encoding='utf-8') as h:
            w=csv.DictWriter(h,fieldnames=list(decomp[0]));w.writeheader();w.writerows(decomp)
        result['Pass']=True
    except Exception as e:result['Error']={'Type':type(e).__name__,'Message':str(e),'Traceback':traceback.format_exc()}
    result.update(Checks=a.checks,CreatedUTC=datetime.datetime.now(datetime.timezone.utc).isoformat(),InputFiles=list(a.files.values()),SourceSHA256=sha(Path(__file__)),IntervalScope='Arithmetic using accepted exported paired indices; not independent RNG or bootstrap coverage validation')
    (out/'report.json').write_text(json.dumps(result,ensure_ascii=False,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    print(json.dumps({'Pass':result['Pass'],'Checks':a.checks,'SHA256':sha(out/'report.json')}));return 0 if result['Pass'] else 1
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',required=True);raise SystemExit(execute(p.parse_args().output))
