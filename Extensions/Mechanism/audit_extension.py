                                                                                 
from pathlib import Path
import argparse,json,csv,hashlib,math,collections
import sys
sys.dont_write_bytecode=True
from request_identity import validate_request_identity
import numpy as np
HERE=Path(__file__).resolve().parent
ap=argparse.ArgumentParser();ap.add_argument('--results',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);ap.add_argument('--request',type=Path);args=ap.parse_args()
assert not args.output.exists();args.output.mkdir(parents=True)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def load(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def rows(p):return list(csv.DictReader(p.open(encoding='utf-8-sig',newline='')))
def truth(x):return str(x).lower() in ('1','true')
def write(name,obj):(args.output/name).write_text(json.dumps(obj,ensure_ascii=False,indent=2,default=lambda x:x.item() if isinstance(x,np.generic) else (_ for _ in ()).throw(TypeError(type(x).__name__)))+'\n',encoding='utf-8')
def writecsv(name,data):
 with (args.output/name).open('w',encoding='utf-8',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
run=load(args.results/'run_report.json');actual_request=args.request or HERE/'request.json'
request,request_bridge=validate_request_identity(HERE/'request.json',actual_request,run)
records=[];scientific=[];inputs={};max_primitive=max_effect=max_envelope=0.0;values=0
fields=['R00','R10','R01','R11','CapacityFirst','DemandSecond','DemandFirst','CapacitySecond','SymmetricCapacity','SymmetricDemand','Interaction','Total']
def effects(z):
 a,b,c,d=z.T;return np.column_stack([a,b,c,d,b-a,d-b,c-a,d-c,((b-a)+(d-c))/2,((c-a)+(d-b))/2,d-b-c+a,d-a])
for e in request['Entries']:
 p=args.results/e['PairID'];pr=load(p/'run_report.json');assert pr['Pass'] and pr['OperatorIdentitiesEqual']
 local=rows(p/'four_state_local.csv');envelopes=rows(p/'four_state_envelopes.csv');summaries=rows(p/'dominance_summary.csv')
 actions=[];parameters=[]
 for package in ['B00','B11']:
  raw=rows(p/f'{package}_signed_connection_actions.csv');actions.append({(x['Case'],int(x['Element']),int(x['End'])):x for x in raw});assert len(actions[-1])==len(raw)
  parameters.append(load(p/f'{package}_connection_parameters.json'))
  for name in [f'{package}_signed_connection_actions.csv',f'{package}_connection_parameters.json',f'{package}_connection_ports.csv']:inputs[str((p/name).relative_to(args.results))]=sha(p/name)
 ports=rows(p/'B00_connection_ports.csv');ports1=rows(p/'B11_connection_ports.csv')
 keyport=lambda x:(int(x['Element']),int(x['Parent']),int(x['Node']))
 mapping={keyport(x):x for x in ports};assert len(mapping)==len(ports)
 assert [(keyport(x),x['End'],x['CatalogIndex']) for x in ports]==[(keyport(x),x['End'],x['CatalogIndex']) for x in ports1]
 for check in ['CentralPlate','CoverPlates']:
  tab=[x for x in local if x['Check']==check];n=len(tab);z=np.empty((n,4));controller_keys=[]
  for ri,x in enumerate(tab):
   port=mapping[(int(x['Element']),int(x['Parent']),int(x['Node']))];en=int(port['End']);gi=int(port['CatalogIndex'])-1
   controller_keys.append(x['Case']+'|E'+x['Element']+'|P'+x['Parent']+'|N'+x['Node']+'|'+x['Detail'])
   for si,(ci,di) in enumerate([(0,0),(1,0),(0,1),(1,1)]):
    param=parameters[ci];g=param['Gussets'][gi];a=actions[di][(x['Case'],int(x['Element']),en)]
    fx,fy,fz=(-float(a[k]) for k in ['Fx_N','Fy_N','Fz_N']);rx=(3-2*en)*g['offset_m']
    my=(-float(a['My_Nm'])+rx*fz)*1000;mz=(-float(a['Mz_Nm'])-rx*fy)*1000
    width=g['width_mm']-g['ny']*max(g['bolt_d_mm']+4,g['hole_d_mm']);t=g['central_t_mm' if check=='CentralPlate' else 'cover_t_mm'];factor=1 if check=='CentralPlate' else 2
    bands=param['Catalog']['q355_design_strength_table'];strength=next(float(v) for limit,v in zip(bands['upper_thickness_mm'],bands['f_MPa']) if t<=limit)
    z[ri,si]=(abs(fx)/(factor*width*t)+abs(mz)/(factor*t*width**2/6)+abs(my)/(factor*width*t**2/6))/strength
  actual=np.array([[float(x[k]) for k in fields] for x in tab]);expected=effects(z)
  primitive=np.max(np.abs(actual[:,:4]-z)/np.maximum(1,np.abs(z)));effect=np.max(np.abs(actual-expected)/np.maximum(1,np.abs(expected)))
  max_primitive=max(max_primitive,float(primitive));max_effect=max(max_effect,float(effect));assert primitive<=1e-12 and effect<=1e-12
  E=next(x for x in envelopes if x['Check']==check);ev=effects(np.max(z,axis=0)[None,:])[0];err=np.max(np.abs(np.array([float(E[k]) for k in fields])-ev)/np.maximum(1,np.abs(ev)));max_envelope=max(max_envelope,float(err));assert err<=1e-12
  controllers=[]
  for col in range(4):
   controllers.append(';'.join(k for k,v in zip(controller_keys,z[:,col]) if abs(v-np.max(z[:,col]))<=1e-9))
  for k,v in zip(['R00Controls','R10Controls','R01Controls','R11Controls'],controllers):assert E[k]==v
  s=next(x for x in summaries if x['Check']==check)
  first=int(np.sum(np.abs(expected[:,4])>np.abs(expected[:,5])));reverse=int(np.sum(np.abs(expected[:,7])>np.abs(expected[:,6])))
  assert first==int(s['CapacityDominantFirst']) and reverse==int(s['CapacityDominantReverse'])
  assert n==int(s['LocalEvaluations']) and truth(E['ControllerChanged'])==(controllers[0]!=controllers[3])
  records.append({'PairID':e['PairID'],'Family':e['Family'],'Topology':e['Topology'],'Category':e['Category'],'Check':check,'LocalEvaluations':n,'IndependentFourStateValues':4*n,'MaximumPrimitiveScaledError':float(primitive),'MaximumEffectScaledError':float(effect),'MaximumEnvelopeScaledError':float(err),'Pass':True})
  scientific.append({'PairID':e['PairID'],'Family':e['Family'],'Topology':e['Topology'],'Category':e['Category'],'Check':check,**{k:float(v) for k,v in zip(fields,ev)},'EnvelopeCapacityDominantFirst':abs(ev[4])>abs(ev[5]),'EnvelopeCapacityDominantReverse':abs(ev[7])>abs(ev[6]),'CapacityDominantFirstCount':first,'CapacityDominantReverseCount':reverse,'LocalEvaluations':n,'ControllerChanged':controllers[0]!=controllers[3],'MaximumAbsoluteLocalInteraction':float(np.max(np.abs(expected[:,10])))})
  values+=4*n
 for name in ['four_state_local.csv','four_state_envelopes.csv','dominance_summary.csv','run_report.json']:inputs[str((p/name).relative_to(args.results))]=sha(p/name)
writecsv('independent_envelopes.csv',scientific);writecsv('pair_check_audit.csv',records)
categories=[]
for category in sorted({x['Category'] for x in request['Population']}):
 pop=[x for x in request['Population'] if x['Category']==category];sel=[x for x in request['Entries'] if x['Category']==category]
 for check in ['CentralPlate','CoverPlates']:
  x=[v for v in scientific if v['Category']==category and v['Check']==check]
  categories.append({'Category':category,'Check':check,'PopulationPairs':len(pop),'PopulationFamilies':len({v['Family'] for v in pop}),'SelectedPairs':len(sel),'SelectedFamilies':len({v['Family'] for v in sel}),'EnvelopeCapacityDominantBothOrders':sum(v['EnvelopeCapacityDominantFirst'] and v['EnvelopeCapacityDominantReverse'] for v in x),'ControllerSwitchPairs':sum(v['ControllerChanged'] for v in x),'PositiveDemandPairs':sum(v['SymmetricDemand']>0 for v in x),'NegativeDemandPairs':sum(v['SymmetricDemand']<0 for v in x),'TotalRatioImprovedPairs':sum(v['Total']<0 for v in x),'MaximumAbsoluteEnvelopeInteraction':max((abs(v['Interaction']) for v in x),default=0)})
writecsv('category_summary.csv',categories)
report={'Pass':True,'Scope':'Independent signed-action capacity arithmetic, both orderings, envelope maxima and controller sets. FE assembly/operator identities and equilibrium are producer checks, not an independent FE model.','ProtocolSHA256':sha(HERE/'protocol.json'),'RequestSHA256':sha(actual_request),'RequestIdentityBridge':request_bridge,'RunReportSHA256':sha(args.results/'run_report.json'),'AuditSourceSHA256':sha(Path(__file__)),'Pairs':len(request['Entries']),'Families':len({e['Family'] for e in request['Entries']}),'Checks':len(records),'IndependentFourStateValues':values,'MaximumPrimitiveScaledError':max_primitive,'MaximumEffectScaledError':max_effect,'MaximumEnvelopeScaledError':max_envelope,'AllPairsEnvelopeCapacityDominantBothOrders':all(x['EnvelopeCapacityDominantFirst'] and x['EnvelopeCapacityDominantReverse'] for x in scientific),'InputFiles':inputs,'NewFESolvesByAudit':0,'InputComputationNewLinearStaticFESolves':run['NewLinearStaticFESolves'],'Categories':categories}
write('report.json',report);print(json.dumps({k:v for k,v in report.items() if k not in ['InputFiles','Categories']}))
