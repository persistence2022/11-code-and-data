                                                                              
from pathlib import Path
import argparse,hashlib,json,sys
sys.dont_write_bytecode=True
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def verify(root=None):
    root=Path(root) if root else Path(__file__).resolve().parents[2]
    entries=[]
    for stem,key in [('code_manifest.json','Code'),('data_manifest.json','Files')]:
        m=json.loads((root/'Verification/Analysis'/stem).read_text(encoding='utf-8-sig'))
        for f in m[key]:
            p=(root/f['Path']).resolve();assert p.is_relative_to(root.resolve())
            assert sha(p)==f['SHA256'],f['Path'];entries.append(f)
    return {'Pass':True,'VerifiedFiles':len(entries),'NewFESolves':0,'NewModelFits':0}
if __name__=='__main__':print(json.dumps(verify()))
