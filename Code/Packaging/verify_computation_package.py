                                                                                
from pathlib import Path
import argparse,hashlib,json
def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(1<<20),b''):h.update(b)
    return h.hexdigest()
def verify(root,records=False):
    root=Path(root).resolve();where=root/'Code/Computation';m=json.loads((where/'source_manifest.json').read_text(encoding='utf-8-sig'))
    for r in m['Files']:
        p=(where/r['Path']).resolve();assert p.is_relative_to(root) and sha(p)==r['SHA256'],p
    n=0
    if records:
        rec=json.loads((root/'Data/Computational/record_manifest.json').read_text(encoding='utf-8-sig'))
        for r in rec['Files']:
            p=(root/r['Path']).resolve();assert p.is_relative_to(root) and sha(p)==r['SHA256'],p;n+=1
    return {'Pass':True,'Scope':'Source and scientific-record content identity','ImplementationSHA256':m['ImplementationSHA256'],'SourceAndInputFiles':len(m['Files']),'RecordFilesVerified':n,'EnginesStarted':0}
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--root',type=Path,default=Path(__file__).resolve().parents[2]);p.add_argument('--records',action='store_true');p.add_argument('--report',type=Path)
    a=p.parse_args();r=verify(a.root,a.records)
    if a.report:
        assert not a.report.exists();a.report.parent.mkdir(parents=True,exist_ok=True);a.report.write_text(json.dumps(r,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(r))
