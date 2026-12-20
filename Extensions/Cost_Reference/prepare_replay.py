                                                                                   
from pathlib import Path,PurePosixPath
import argparse,hashlib,json,shutil,datetime
ROOT=Path(__file__).resolve().parent
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def relative_file(text):
    q=PurePosixPath(text)
    if q.is_absolute() or '..' in q.parts or ':' in text or '\\' in text:raise ValueError('Unsafe relative path: '+text)
    p=(ROOT/q).resolve()
    if not p.is_relative_to(ROOT.resolve()):raise ValueError('Path escapes module')
    return p
def runtime_entries(mode):
    if mode not in ('smoke','formal'):raise ValueError('Choose smoke or formal')
    inv=json.loads((ROOT/'Packaging/runtime_inventory.json').read_text(encoding='utf-8'))
    entries=list(inv['RuntimeBaseFiles'])
    if len(entries)!=inv['RuntimeBaseFileCount'] or len({r['Path'] for r in entries})!=len(entries) or not entries:raise ValueError('Runtime inventory count mismatch')
    if mode=='formal':
        entries.append(inv['FormalAdditionalGateFile'])
        content=json.loads((ROOT/'Content_Manifest.json').read_text(encoding='utf-8'))
        entries.append(next(r for r in content['Files'] if r['Path']=='Audit/audit_comparator.py'))
    for r in entries:
        if sha(relative_file(r['Path']))!=r['SHA256']:raise ValueError('Identity mismatch: '+r['Path'])
    if mode=='formal':
        gate=json.loads((ROOT/'Results/smoke/run_report.json').read_text(encoding='utf-8'))
        if not(gate['Pass'] and gate['ReferenceIdentityPass'] and gate['SourceBindingSHA256']==sha(ROOT/'Protocol/source_binding.json')):raise ValueError('Smoke gate mismatch')
    return entries
def prepare(mode,output):
    entries=runtime_entries(mode);out=Path(output).expanduser().resolve();source=ROOT.resolve()
    if out.exists():raise FileExistsError('Fresh output directory required: '+str(out))
    if out.is_relative_to(source) or source.is_relative_to(out):raise ValueError('Output must be separate from the delivered module')
    if not out.parent.is_dir():raise FileNotFoundError('Output parent does not exist')
    out.mkdir()
    files=[]
    try:
        for r in entries:
            dest=out/r['Path'];dest.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(relative_file(r['Path']),dest)
            actual=sha(dest)
            if actual!=r['SHA256']:raise ValueError('Copied byte mismatch: '+r['Path'])
            files.append({'Path':r['Path'],'SHA256':actual,'Bytes':dest.stat().st_size})
        escaped=(out/'Comparator').as_posix().replace("'","''")
        report={'Pass':True,'Mode':mode,'ConstructionOnly':True,'MATLABLaunched':False,'SourceModule':str(ROOT),'WorkingDirectory':str(out),'Files':files,'RuntimeInventorySHA256':sha(ROOT/'Packaging/runtime_inventory.json'),'ConstructorSHA256':sha(Path(__file__)),'MATLABCommand':f"addpath('{escaped}'); run_comparator('{mode}');",'CreatedUTC':datetime.datetime.now(datetime.timezone.utc).isoformat()}
    except Exception as e:
        report={'Pass':False,'Mode':mode,'ConstructionOnly':True,'MATLABLaunched':False,'Error':str(e),'CopiedFilesBeforeFailure':files}
        (out/'construction_report.json').write_text(json.dumps(report,indent=2,ensure_ascii=False)+'\n',encoding='utf-8');raise
    (out/'construction_report.json').write_text(json.dumps(report,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
    return report
def verify():
    runtime_entries('formal')
    manifest=json.loads((ROOT/'Content_Manifest.json').read_text(encoding='utf-8'))
    for r in manifest['Files']:
        if sha(relative_file(r['Path']))!=r['SHA256']:raise ValueError('Module file mismatch: '+r['Path'])
    expected={r['Path'] for r in manifest['Files']}|{'Content_Manifest.json'}
    actual={p.relative_to(ROOT).as_posix() for p in ROOT.rglob('*') if p.is_file()}
    if actual!=expected:raise ValueError('Unexpected or missing module files: '+str(sorted(actual^expected)))
    return {'Pass':True,'ModuleFiles':len(expected),'RuntimeBaseFiles':len(runtime_entries('smoke')),'FormalGateFiles':1,'FormalAuditFiles':1,'MATLABLaunched':False,'NewFESolves':0}
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--verify',action='store_true');p.add_argument('--mode',choices=['smoke','formal']);p.add_argument('--output',type=Path);a=p.parse_args()
    if a.verify:
        if a.mode or a.output:p.error('--verify takes no mode or output')
        result=verify()
    else:
        if not a.mode or not a.output:p.error('Specify --mode and --output')
        result=prepare(a.mode,a.output)
    print(json.dumps(result,ensure_ascii=False,indent=2))
if __name__=='__main__':main()
