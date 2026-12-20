                                                                                      

                                                                                  
                                                                                   
                                                                                 
   
from pathlib import Path
import argparse,copy,hashlib,json,sys
sys.dont_write_bytecode=True
from owned_windows_job import run_owned
HERE=Path(__file__).resolve().parent
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
def prepare(archive,out,matlab,execute):
    archive=archive.resolve();out=out.resolve();assert not out.exists(),'Refuse overwrite'
    source=json.loads((HERE/'source_binding.json').read_text(encoding='utf-8'))
    for x in source['Files']:assert sha(HERE/x['Path'])==x['SHA256'],x['Path']
    assert sha(HERE/'request.json')==source['RequestSHA256']
    original=json.loads((HERE/'request.json').read_text(encoding='utf-8'));request=copy.deepcopy(original)
    request['ArchiveRoot']=str(archive)
    assert {k:v for k,v in request.items() if k!='ArchiveRoot'}=={k:v for k,v in original.items() if k!='ArchiveRoot'}
    for e in request['Entries']:
        for c in e['Candidates']:
            for f in c['Files']:assert sha(archive/f['Path'])==f['SHA256'],f['Path']
                                                                          
    retained=json.loads((HERE/'retained_reference_binding.json').read_text(encoding='utf-8'))
    for f in retained['Files']:assert sha(archive/f['Path'])==f['SHA256'],f['Path']
    out.mkdir(parents=True);rp=out/'request.json';rp.write_text(json.dumps(request,indent=2,ensure_ascii=False),encoding='utf-8')
    bridge={'Pass':True,'Scope':'Archive-root relocation only. Original scientific request and source bytes are preserved.',
            'SourceBindingSHA256':sha(HERE/'source_binding.json'),'OriginalRequestSHA256':sha(HERE/'request.json'),
            'RelocatedRequestSHA256':sha(rp),'OnlyChangedField':'ArchiveRoot','ArchiveRoot':str(archive),'Executed':execute}
    (out/'relocation_bridge.json').write_text(json.dumps(bridge,indent=2),encoding='utf-8')
    def q(x):return "'"+str(x).replace('\\','/').replace("'","''")+"'"
    batch=out/'batch.m';batch.write_text('addpath('+q(HERE)+');run_extension('+q(rp)+','+q(out/'results')+');',encoding='utf-8')
    if not execute:return bridge
    policy={'StartFreeGiB':7.1,'HostReserveGiB':2,'MaximumGroupPrivateGiB':5,'MaximumGroupWorkingGiB':5,'SampleInterval_s':0.5}
    result=run_owned([str(matlab),'-batch','run('+q(batch)+')'],out,out/'matlab.log',out/'process_report.json',policy,900)
    return {'Pass':result['Pass'],'ReturnCode':result.get('ReturnCode'),'Elapsed_s':result['Elapsed_s']}
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--archive-root',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--matlab',type=Path);p.add_argument('--execute',action='store_true');p.add_argument('--resource-window-authorized',action='store_true');a=p.parse_args()
    assert not a.execute or (a.resource_window_authorized and a.matlab and a.matlab.is_file()),'Execution needs explicit MATLAB executable and coordinated window'
    result=prepare(a.archive_root,a.output,a.matlab,a.execute);print(json.dumps(result));sys.exit(0 if result['Pass'] else 1)
