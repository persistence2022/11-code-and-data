                                                                             
from pathlib import Path
import sys,json,csv,math,hashlib
import numpy as np
from odbAccess import openOdb
def sha(p):
 h=hashlib.sha256()
 with open(p,'rb') as s:
  for b in iter(lambda:s.read(1048576),b''):h.update(b)
 return h.hexdigest()
def dat(v):
 try:a=v.dataDouble
 except Exception:a=v.data
 return np.atleast_1d(a).astype(float)
def vec(fr,var):return {v.nodeLabel:dat(v) for v in fr.fieldOutputs[var].values} if var in fr.fieldOutputs else {}
def rotation(v):
 t=np.linalg.norm(v)
 if t<1e-14:return np.eye(3)
 a=v/t;S=np.array([[0,-a[2],a[1]],[a[2],0,-a[0]],[-a[1],a[0],0]])
 return np.eye(3)+math.sin(t)*S+(1-math.cos(t))*(S@S)
def logrot(R):
 t=math.acos(np.clip((np.trace(R)-1)/2,-1,1));v=np.array([R[2,1]-R[1,2],R[0,2]-R[2,0],R[1,0]-R[0,1]])
 return v/2 if t<1e-8 else v*t/(2*math.sin(t))
def dump(path,rows):
 with path.open('w',newline='',encoding='utf-8') as s:
  w=csv.DictWriter(s,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

inp=Path(sys.argv[1]);name=inp.stem;job=inp.parent;out=job/'exports';out.mkdir(exist_ok=True)
model=json.loads(inp.with_suffix('.model.json').read_text(encoding='utf-8'));meta=json.loads(inp.with_suffix('.manifest.json').read_text(encoding='utf-8'))
xyz=np.array(model['nodes']);nn=len(xyz);forces=np.zeros((nn,6))
for r in model['cases'][0]['nodal']:forces[int(r[0])-1]+=r[1:]
applied=forces[:,:3].sum(axis=0);fixed=np.array(meta['fixed_roots'],int)-1
initialmoment=np.cross(xyz,forces[:,:3]).sum(axis=0)+forces[:,3:].sum(axis=0)
before=sha(inp.with_suffix('.odb'));odb=openOdb(str(inp.with_suffix('.odb')),readOnly=True)
rows=[];nodal=[];history=[];parent=[];connectors=[];endforces=[];components=[];wprev=0.;u_prev=np.zeros((nn,3));r_prev=np.zeros((nn,3));lam_prev=0.;peaks=[]
try:
 status=str(odb.diagnosticData.jobStatus)
 step=odb.steps['C001'];hist={}
 for reg in step.historyRegions.values():
  for var,v in reg.historyOutputs.items():
   if var.startswith('ALL'):
    hist[var]=dict(v.data);history += [dict(Variable=var,Time=t,Value=x) for t,x in v.data]
 for k,fr in enumerate(step.frames):
  U=vec(fr,'U');R=vec(fr,'UR');RF=vec(fr,'RF');RM=vec(fr,'RM')
  if not U:continue
  u=np.array([U.get(i,np.zeros(3)) for i in range(1,nn+1)]);rot=np.array([R.get(i,np.zeros(3)) for i in range(1,nn+1)])
  rf=np.array([RF.get(i,np.zeros(3)) for i in range(1,nn+1)]);rm=np.array([RM.get(i,np.zeros(3)) for i in range(1,nn+1)])
  lam=float(fr.frameValue) if meta['analysis']!='LA' else float(k>0);current=xyz+u
  F=rf[fixed].sum(axis=0)+lam*applied
  M=(np.cross(current[fixed],rf[fixed])+rm[fixed]).sum(axis=0)+lam*(np.cross(current,forces[:,:3]).sum(axis=0)+forces[:,3:].sum(axis=0))
                                                               
  if meta['analysis']=='LA':M=(np.cross(xyz[fixed],rf[fixed])+rm[fixed]).sum(axis=0)+lam*initialmoment
  dwork=np.sum(forces[:,:3]*(u-u_prev))
  for i in np.flatnonzero(np.linalg.norm(forces[:,3:],axis=1)>0):dwork+=np.dot(forces[i,3:],logrot(rotation(rot[i])@rotation(r_prev[i]).T))
  wprev+=(lam+lam_prev)/2*dwork;u_prev=u;r_prev=rot;lam_prev=lam
  sf={};sm={};stress=0.;maxstrain=0.;maxpe=0.;maxnative=0.;control=0;controlgroup='';pvals={}
  if 'S' in fr.fieldOutputs:
   field=fr.fieldOutputs['S'];components=tuple(field.componentLabels)
   for bulk in field.bulkDataBlocks:
    values=np.asarray(bulk.data,dtype=float)
    if not len(values):continue
    ss={n:values[:,i] for i,n in enumerate(components)};zz=np.zeros(len(values));a=ss.get('S11',zz);b=ss.get('S22',zz);c=ss.get('S33',zz)
    mises=np.sqrt(np.maximum(0,.5*((a-b)**2+(b-c)**2+(c-a)**2)+3*(ss.get('S12',zz)**2+ss.get('S13',zz)**2+ss.get('S23',zz)**2)))
    maxnative=max(maxnative,float(np.max(mises)))
  conn={};maxcardan=0.;maxlawerror=0.
  for var in ('CU','CUR','CTF','CTM'):
   if var in fr.fieldOutputs:
    field=fr.fieldOutputs[var]
    for v in field.values:conn.setdefault(v.elementLabel,{}).update(dict(zip(field.componentLabels,dat(v))))
  for port in meta.get('connector_ports',[]):
   val=conn[port['connector_element']];maxcardan=max(maxcardan,abs(val.get('CUR2',0.)))
   for axis,stiff in port['stiffness'].items():maxlawerror=max(maxlawerror,abs(val['CTM'+axis]-stiff*val['CUR'+axis]))
   connectors.append(dict(Frame=k,LoadFraction=lam,Connector=port['connector_element'],Element=port['element'],End=port['end'],**val))
  for var,store in [('SF',sf),('SM',sm)]:
   if var in fr.fieldOutputs:
    for v in fr.fieldOutputs[var].values:store[(v.elementLabel,getattr(v,'integrationPoint',0))]=dat(v)
  for key,N in sf.items():
   eid=key[0]
   if eid>len(model['elements']):continue
   e=model['elements'][eid-1]
   if not e['group'].startswith('lattice_'):continue
   D=e['outer_diameter_m'];t=e['thickness_m'];A=math.pi*(D**2-(D-2*t)**2)/4;I=math.pi*(D**4-(D-2*t)**4)/64;MM=sm.get(key,np.zeros(3))
   sig=abs(N[0])/A+np.hypot(MM[0],MM[1])*D/2/I;tau=abs(MM[2])*D/2/(2*I) if len(MM)>2 else 0.;eq=math.sqrt(sig*sig+3*tau*tau)
   if eq>stress:stress=eq;control=e['parent_id'];controlgroup=e['group']
   p=e['parent_id'];v=pvals.setdefault(p,[0.,float('inf'),-float('inf'),0.,e['group']]);v[0]=max(v[0],eq);v[1]=min(v[1],N[0]);v[2]=max(v[2],N[0]);v[3]=max(v[3],np.hypot(MM[0],MM[1]))
   if p==meta['spec'].get('selected_parent'):
    components.append(dict(Frame=k,LoadFraction=lam,Parent=p,Element=eid,IntegrationPoint=key[1],N_N=float(N[0]),M1_Nm=float(MM[0]),M2_Nm=float(MM[1]),T_Nm=float(MM[2]),AxialStress_Pa=float(abs(N[0])/A),BendingStress_Pa=float(np.hypot(MM[0],MM[1])*D/2/I),TorsionStress_Pa=float(tau),Nominal_Pa=float(eq)))
  for var in ('E','PEEQ'):
   if var in fr.fieldOutputs:
    val=max((np.max(np.abs(np.asarray(b.data,dtype=float))) for b in fr.fieldOutputs[var].bulkDataBlocks if len(b.data)),default=0.)
    if var=='E':maxstrain=float(val)
    else:maxpe=float(val)
                                                                             
  strainproxy=stress/206e9
  hu=u[model['key_nodes']['hub']-1];cu=u[model['key_nodes']['cut']-1]
  work=hist.get('ALLWK',{}).get(float(fr.frameValue),float('nan'));se=hist.get('ALLSE',{}).get(float(fr.frameValue),float('nan'));pd=hist.get('ALLPD',{}).get(float(fr.frameValue),0.);sd=hist.get('ALLSD',{}).get(float(fr.frameValue),0.)
  row=dict(Job=name,Case=meta['cases'][0]['id'],Frame=k,LoadFraction=lam,HubUxy_m=float(np.linalg.norm(hu[:2])),CutUxy_m=float(np.linalg.norm(cu[:2])),MaxU_m=float(np.linalg.norm(u,axis=1).max()),SampledNominal_Pa=stress,ControlParent=control,ControlGroup=controlgroup,MaxAbsE=maxstrain,ElasticStrainProxy=strainproxy,MaxPEEQ=maxpe,ForceResidual_N=float(np.linalg.norm(F)),MomentResidual_Nm=float(np.linalg.norm(M)),ForcePass=bool(np.linalg.norm(F)<=max(5,1e-6*lam*np.linalg.norm(applied))),MomentPass=bool(np.linalg.norm(M)<=max(20,2e-6*lam*np.linalg.norm(initialmoment))),ALLWK=work,ALLSE=se,ALLPD=pd,ALLSD=sd,IndependentWork_J=float(wprev),EnergyResidualRelative=float(abs(work-se-pd)/max(abs(work),1)) if np.isfinite(work) else None,WorkDifferenceRelative=float(abs(wprev-work)/max(abs(work),1)) if np.isfinite(work) else None)
  rows.append(row)
  row.update(MaxNativeMises_Pa=maxnative,MaxCardanMiddleAngle_rad=maxcardan,MaxConnectorLawError_Nm=maxlawerror)
  for p,v in sorted(pvals.items()):parent.append(dict(Frame=k,LoadFraction=lam,Parent=p,Group=v[4],SampledNominal_Pa=v[0],MinN_N=v[1],MaxN_N=v[2],MaxBendingMoment_Nm=v[3]))
  if k==len(step.frames)-1 and 'NFORC1' in fr.fieldOutputs:
   raw={}
   for j in range(6):
    for v in fr.fieldOutputs['NFORC'+str(j+1)].values:raw.setdefault((v.elementLabel,v.nodeLabel),np.zeros(6))[j]=dat(v)[0]
   for (eid,node),vals in sorted(raw.items()):
    if eid>len(model['elements']):continue
    e=model['elements'][eid-1];row=dict(Element=eid,Parent=e['parent_id'],Node=node,Group=e['group'],Side='I' if node==e['n1'] else 'J')
    for j in range(6):row['NativeNFORC'+str(j+1)]=float(vals[j])
    endforces.append(row)
                                                                               
  for i in range(nn):nodal.append(dict(Frame=k,LoadFraction=lam,Node=i+1,Ux=u[i,0],Uy=u[i,1],Uz=u[i,2],Rx=rot[i,0],Ry=rot[i,1],Rz=rot[i,2],RFx=rf[i,0],RFy=rf[i,1],RFz=rf[i,2],RMx=rm[i,0],RMy=rm[i,1],RMz=rm[i,2]))
finally:odb.close()
assert before==sha(inp.with_suffix('.odb'))
dump(out/'frames.csv',rows);dump(out/'nodes.csv',nodal);dump(out/'parent_actions.csv',parent)
if history:dump(out/'energy.csv',history)
if connectors:dump(out/'connectors.csv',connectors)
if endforces:dump(out/'native_end_forces.csv',endforces)
if components:dump(out/'selected_member_components.csv',components)
(out/'extraction.json').write_text(json.dumps({'job':name,'status':status,'odb_sha256':before,'read_only_unchanged':True,'input_sha256':sha(inp),'extractor_sha256':sha(__file__),'frame_count':len(rows),'last_lambda':rows[-1]['LoadFraction'],'all_frame_force_pass':all(r['ForcePass'] for r in rows),'all_frame_moment_pass':all(r['MomentPass'] for r in rows),'stress_scope':'Native SF/SM Gauss samples; no exact continuous or shell stress claim.'},indent=2),encoding='utf-8')
print(json.dumps(rows[-1]));print(status)
