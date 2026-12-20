                                                                        

                                                                           
                                                                           
   
from pathlib import Path
import argparse,csv,hashlib,json
import numpy as np
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[2]
def read(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def csvread(p):
 with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
 p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);a=p.parse_args();assert not a.output.exists();rows=[];evidence=[]
 data=ROOT/'Data/Computational/Supplementary'
 for t in ['N','V','X1','X2','X3','Lambda']:
  rp=data/'NativeReferences'/t/'abaqus_reference.json';ref=read(rp);expected=np.asarray(ref['PhysicalNodeU_UR']);nn=len(expected)
  for kind in ['Elastic','Stability']:
   folder=data/'NativeSixForms'/t/kind;out=folder/'Extracted';saved=read(folder/'selected_comparison.json');nodes=csvread(out/'nodes.csv');last=max(int(r['Frame']) for r in nodes);look={int(r['Node']):r for r in nodes if int(r['Frame'])==last}
   u=np.array([[float(look[n][v]) for v in ['Ux','Uy','Uz']] for n in range(1,nn+1)]);err=float(np.linalg.norm(u-expected[:,:3])/np.linalg.norm(expected[:,:3]));sp=csvread(out/'spectrum.csv');ext=read(out/'extraction.json')
   gates=dict(Displacement=err<=1e-4,Force=ext['all_frame_force_pass'],Moment=ext['all_frame_moment_pass']);row=dict(Topology=t,Role=kind,TranslationRelativeL2=err)
   assert abs(err-saved['TranslationRelativeL2'])<=1e-14
   if kind=='Elastic':
    f=np.array([float(z['Value']) for z in sp if z['Step']=='MODES']);fr=np.asarray(ref['Frequency_Hz']).ravel();ferr=float(np.max(abs(f-fr)/fr));gates['Frequency']=ferr<=1e-3
    shapes=csvread(out/'spectrum_shapes.csv');modal={(int(z['Mode']),int(z['Node'])):[float(z[v]) for v in ['Ux','Uy','Uz']] for z in shapes if z['Step']=='MODES'}
    aa=np.column_stack([np.asarray([modal[(m,n)] for n in range(1,nn+1)]).ravel() for m in range(1,7)]);ix=np.array([6*n+j for n in range(nn) for j in range(3)]);bb=np.asarray(ref['PhysicalNodalModes'])[ix,:]
    qa,_=np.linalg.qr(aa,mode='reduced');qb,_=np.linalg.qr(bb,mode='reduced');co=float(np.clip(np.linalg.svd(qa.T@qb,compute_uv=False),0,1).min());gates['ModalSubspace']=co>=.99
    assert abs(ferr-saved['SixFrequencyMaximumRelativeError'])<1e-14 and abs(co-saved['ModalSubspaceMinimumCosine'])<1e-12
    row.update(SixFrequencyMaximumRelativeError=ferr,ModalSubspaceMinimumCosine=co)
   else:
    eta=min(float(z['Value']) for z in sp if z['Step']=='BUCKLE' and float(z['Value'])>0);e=abs(eta-ref['EtaFirst'])/ref['EtaFirst'];gates['PositiveInstability']=e<=.01;assert abs(e-saved['FirstEtaRelativeError'])<1e-14;row.update(FirstEtaRelativeError=e,FirstEtaNative=eta,FirstEtaMATLAB=ref['EtaFirst'])
   row.update(Pass=all(gates.values()),Gates=gates);rows.append(row)
   for q in [rp,folder/'selected_comparison.json',*out.glob('*.csv'),out/'extraction.json']:evidence.append(dict(Path=q.relative_to(ROOT).as_posix(),SHA256=sha(q)))
 report=dict(Pass=len(rows)==12 and all(z['Pass'] for z in rows),NewNativeSolves=0,Scope='Independent arithmetic replay of retained native extracted data and current packaged MATLAB reference',Comparisons=rows,Evidence=evidence)
 a.output.mkdir(parents=True);(a.output/'run_report.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8');print(json.dumps({'Pass':report['Pass'],'Comparisons':len(rows)}))
if __name__=='__main__':main()
