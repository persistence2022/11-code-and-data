                                                                                

                                                                           
                                                                            
   
from pathlib import Path
import argparse,hashlib,importlib.util,json,sys
sys.dont_write_bytecode=True
ROOT=Path(__file__).resolve().parents[2]
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1<<20),b''):h.update(b)
 return h.hexdigest()
def main():
 p=argparse.ArgumentParser();p.add_argument('--records-root',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();assert not a.output.exists()
 mp=ROOT/'Code/Computation/source_manifest.json';manifest=json.loads(mp.read_text(encoding='utf-8'))
 for r in manifest['Files']:
  q=(mp.parent/r['Path']).resolve();assert q.is_relative_to(ROOT) and sha(q)==r['SHA256']
 src=ROOT/'Code/Computation/Supplementary/summarize_co_design.py';sp=importlib.util.spec_from_file_location('factorial_summary',src);m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m)
 pp=src.parent/'analysis_protocol.json';protocol=m.read(pp);old=protocol['PhysicsIdentitySHA256'];protocol['PhysicsIdentitySHA256']=manifest['ImplementationSHA256']
 dp=ROOT/'Data/Computational/Inputs/designs.json';designs=m.read(dp)
 receipts,evidence=m.verify_catalogue(designs,a.records_root,protocol);candidates=[];screens=[]
 for d in designs:
  c,s=m.load_candidate(d,a.records_root/d['id'],receipts[d['id']],protocol);candidates.append(c);screens.extend(s)
 assert len(candidates)==1152 and len(screens)==18432
 tables=m.analysis_tables(candidates,protocol);tables.update(candidates=candidates,screens_long=screens)
 a.output.mkdir(parents=True)
 for name,rows in tables.items():m.csvwrite(a.output/(name+'.csv'),rows)
 (a.output/'source_evidence.json').write_text(json.dumps(evidence,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
 report=dict(Pass=True,Complete=True,CandidateCount=1152,ScreenRows=18432,Scope='Same factorial formulas and thresholds applied to a complete freshly recomputed catalogue under the named implementation',OriginalScientificPhysicsIdentitySHA256=old,ImplementationSHA256=manifest['ImplementationSHA256'],SourceManifestSHA256=sha(mp),OriginalAnalysisProtocolSHA256=sha(pp),AnalysisSourceSHA256=sha(src),AdapterSHA256=sha(Path(__file__)),DesignsSHA256=sha(dp),ChangedProtocolFields=['PhysicsIdentitySHA256'],ScientificThresholdsOrDesignDomainChanged=False,Evidence=[dict(Path=q.name,SHA256=sha(q)) for q in sorted(a.output.iterdir()) if q.is_file()])
 (a.output/'run_report.json').write_text(json.dumps(report,indent=2,ensure_ascii=False)+'\n',encoding='utf-8');print(json.dumps({'Pass':True,'Candidates':1152}))
if __name__=='__main__':main()
