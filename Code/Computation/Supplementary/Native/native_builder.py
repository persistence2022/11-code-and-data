                                                                  

                                                                        
                                                                          
                                                                       
                                                                   
   
import copy, json, math, re, shutil, sys
from pathlib import Path
import numpy as np
from beam_input_exporter import export, digest

ROOT=None
SOURCE=None
PROTOCOL=None
def f(x):return format(float(x),'.16g')
def write(p,obj):p.write_text(json.dumps(obj,indent=2,ensure_ascii=False),encoding='utf-8')

def remesh(src,case_id,refinement=1):
    if isinstance(src['cases'],dict):src=copy.deepcopy(src);src['cases']=[src['cases']]
    m=copy.deepcopy(src);m['cases']=[copy.deepcopy(next(c for c in src['cases'] if c['id']==case_id))]
    c=m['cases'][0];xyz=np.array(src['nodes'],float);nodes=xyz.tolist();new=[];mapping={};forces={}
    for row in c['nodal']:forces[int(row[0])]=np.array(row[1:],float)
    qmap={}
    for row in c.get('element_loads_global_N_m',[]):qmap[int(row[0])]=qmap.get(int(row[0]),np.zeros(3))+row[1:]
    groups=c['gravity_groups'];groups=[groups] if isinstance(groups,str) else groups;g=np.array(c['gravity_m_s2'])
    for pm in src['point_masses']:
        if groups==['all'] or pm['group'] in groups:forces.setdefault(int(pm['node']),np.zeros(6))[:3]+=pm['mass_kg']*g
    for eid,e in enumerate(src['elements'],1):
        x1=xyz[e['n1']-1];x2=xyz[e['n2']-1];L=np.linalg.norm(x2-x1)
        D=e['outer_diameter_m'];t=e['thickness_m'];A=math.pi*(D*D-(D-2*t)**2)/4
        q=np.array(qmap.get(eid,np.zeros(3)))
        if groups==['all'] or e['group'] in groups:q+=g*A*e['density_kg_m3']*e.get('gravity_mass_factor',1)
                                                                             
                                                                               
        intervals=refinement if np.linalg.norm(q)>0 else 1
        svalues=[0.]; weights={}
        if np.linalg.norm(q)>0:
            for k in range(intervals):
                for z in ((1-1/math.sqrt(3))/2,(1+1/math.sqrt(3))/2):
                    s=(k+z)/intervals;svalues.append(s);weights[s]=L/(2*intervals)
                if k<intervals-1:svalues.append((k+1)/intervals)
        svalues.append(1.);svalues=sorted(set(svalues));ids=[e['n1']]
        for s in svalues[1:-1]:
            nodes.append((x1+s*(x2-x1)).tolist());n=len(nodes);ids.append(n)
            if s in weights:forces.setdefault(n,np.zeros(6))[:3]+=weights[s]*q
        ids.append(e['n2']);mapping[eid]=[]
        for j in range(len(ids)-1):
            a=copy.deepcopy(e);a['n1']=ids[j];a['n2']=ids[j+1]
            a['release_i_ry']=bool(e.get('release_i_ry',False) and j==0)
            a['release_j_ry']=bool(e.get('release_j_ry',False) and j==len(ids)-2)
            if 'joint' in a:
                if j!=0:a['joint']['alpha_i']=[None,None,None]
                if j!=len(ids)-2:a['joint']['alpha_j']=[None,None,None]
            new.append(a);mapping[eid].append(len(new))
    m['nodes']=nodes;m['elements']=new
    for member in m['members']:member['element_ids']=[i for eid in member['element_ids'] for i in mapping[eid]]
    c['nodal']=[[i]+v.tolist() for i,v in sorted(forces.items()) if np.any(v)]
    c['gravity_m_s2']=[0,0,0];c['gravity_groups']=[];c['element_loads_global_N_m']=[]
    m['metadata']['r9_load_contract']='Reference dead point forces at two Gauss nodes per original straight element, exact cubic virtual-work integration in LA; total force invariant with deformation. Upper imported fixed, no duplicate upper gravity.'
    m['metadata']['r9_source_node_count']=len(xyz);m['metadata']['r9_refinement']=refinement
    return m,mapping

def add_ports(m):
    ports=[]
    for eid,e in enumerate(m['elements'],1):
        for side,end,key in [('i',1,'n1'),('j',2,'n2')]:
            alpha=e.get('joint',{}).get('alpha_'+side,[None,None,None])
            axes=[i for i in (1,2) if alpha[i] is not None and alpha[i]>0]
            if not axes:continue
            assert alpha[0] is None,'Torsion flexibility not enabled in this validated adapter'
            old=e[key];m['nodes'].append(list(m['nodes'][old-1]));port=len(m['nodes']);e[key]=port
            D=e['outer_diameter_m'];t=e['thickness_m'];I=math.pi*(D**4-(D-2*t)**4)/64;L=e['joint']['reference_length_m']
            stiffness={str(i+1):float(alpha[i]*e['young_pa']*I/L) for i in axes}
            ports.append(dict(element=eid,end=end,original_node=old,port_node=port,stiffness=stiffness,reference_length_m=L,alpha=alpha))
            if 1 in axes:e['release_'+side+'_ry']=False
    m['r9_connector_ports']=ports
    return ports

def imperfection(m,imp):
    original=np.array(m['nodes']);pert=np.zeros_like(original)
    kind=imp.get('kind','none')
    if kind in ('local','combined'):
        for mem in m['members']:
            if mem['parent_id'] not in imp.get('parents',[19,24]):continue
            i,j=mem['n1']-1,mem['n2']-1;d=original[j]-original[i];L=np.linalg.norm(d);x=d/L
            y=np.array(mem['local_y'],float);y-=x*np.dot(x,y);y/=np.linalg.norm(y);z=np.cross(x,y)
            ids=set(n-1 for eid in mem['element_ids'] for n in (m['elements'][eid-1]['n1'],m['elements'][eid-1]['n2']))
            for k in ids-{i,j}:
                s=np.dot(original[k]-original[i],x)/L;pert[k]=imp['sign']*L/imp['denominator']*math.sin(math.pi*s)*z
    if kind in ('sway','combined'):
        H=m['metadata']['lattice_height_m'];z=np.clip(original[:,2]/H,0,1);angle=math.radians(imp.get('angle',225));direction=np.array([math.cos(angle),math.sin(angle),0])
        pert+=H/imp.get('sway_denominator',1000)*np.sin(math.pi*z/2)[:,None]*direction
    m['nodes']=(original+pert).tolist()
    for e in m['elements']:
        x=np.array(m['nodes'][e['n2']-1])-m['nodes'][e['n1']-1];x/=np.linalg.norm(x);y=np.array(e['local_y'],float);y-=x*np.dot(x,y);y/=np.linalg.norm(y);e['local_y']=y.tolist()
    return pert

def nonlinear_header(lines,m,material,radial=3,circum=16):
    parent={a['slave']:a['master'] for a in m['rigid_links']}
    def root(n):
        while n in parent:n=parent[n]
        return n
    out=[];i=0
    while i<len(lines):
        if lines[i].upper()=='*EQUATION':i+=3;continue
        if lines[i].startswith('*BEAM GENERAL SECTION') and material!='general_elastic':
            eid=int(re.search(r'ELSET=B(\d+)',lines[i]).group(1));e=m['elements'][eid-1]
            E=e['young_pa'];nu=E/(2*e['shear_pa'])-1
            out += [f'*MATERIAL, NAME=MAT{eid}','*ELASTIC',f'{f(E)}, {f(nu)}','*DENSITY',f(e['density_kg_m3']*e.get('mass_factor',1))]
            if material=='nominal_epp' and e['group'].startswith('lattice_'):
                fy=355e6 if e['thickness_m']<=.016+1e-10 else 345e6 if e['thickness_m']<=.04+1e-10 else 335e6
                out += ['*PLASTIC',f'{f(fy)}, 0.']
            out += [f'*BEAM SECTION, SECTION=THICK PIPE, MATERIAL=MAT{eid}, ELSET=B{eid}',f'{f(e["outer_diameter_m"]/2)}, {f(e["thickness_m"])}',lines[i+2],f'{radial}, {circum}']
            i+=4;continue
        out.append(lines[i]);i+=1
    idx=next(i for i,s in enumerate(out) if s.startswith('*BOUNDARY'))
    out[idx:idx]=['*MPC']+[f'BEAM, {slave}, {root(slave)}' for slave in sorted(parent)]
    ports=m.get('r9_connector_ports',[])
    if ports:
                                                                               
        first=len(m['elements'])+sum((pm['mass_kg']>0)+int(any(v>0 for v in pm.get('inertia_kg_m2',[0,0,0]))) for pm in m['point_masses'])+1
        extra=[]
        for j,port in enumerate(ports):
            eid=first+j;name=f'JC{eid}';ori=f'JO{eid}';beh=f'JB{eid}';e=m['elements'][port['element']-1]
            x=np.array(m['nodes'][e['n2']-1])-m['nodes'][e['n1']-1];x/=np.linalg.norm(x);y=np.array(e['local_y']);y-=x*np.dot(x,y);y/=np.linalg.norm(y)
            port['axes']=[x.tolist(),y.tolist(),np.cross(x,y).tolist()];port['connector_element']=eid
            extra += [f'*ELEMENT, TYPE=CONN3D2, ELSET={name}',f'{eid}, {port["original_node"]}, {port["port_node"]}',f'*ELSET, ELSET=JOINTS',str(eid),f'*ORIENTATION, NAME={ori}, SYSTEM=RECTANGULAR',', '.join(f(v) for v in [*x,*y]),f'*CONNECTOR BEHAVIOR, NAME={beh}']
            for axis,k in sorted(port['stiffness'].items()):extra += [f'*CONNECTOR ELASTICITY, COMPONENT={int(axis)+3}',f(k)]
            extra += [f'*CONNECTOR SECTION, ELSET={name}, BEHAVIOR={beh}','JOIN, CARDAN',ori+','+ori,'*CONNECTOR MOTION']
            extra += [f'{name}, {axis+3}' for axis in (1,2,3) if str(axis) not in port['stiffness']]
        idx=next(i for i,s in enumerate(out) if s.startswith('*BOUNDARY'));out[idx:idx]=extra
    return out

def build(spec):
    name=spec['name'];dest=ROOT/'03_results/abaqus'/name
    assert not dest.exists(),name+' already exists'
    assert ROOT is not None and PROTOCOL is not None, 'Use explicit output-root and protocol arguments'
    srcpath=Path(spec['model_path'])
    src=json.loads(srcpath.read_text(encoding='utf-8-sig'));m,mapping=remesh(src,spec['case'],spec.get('refinement',1))
    for row in m['cases'][0]['nodal']:
        for i in range(1,7):row[i]*=spec.get('load_scale',1.)
    ports=add_ports(m);pert=imperfection(m,spec.get('imperfection',{'kind':'none'}));dest.mkdir(parents=True)
    modelpath=dest/(name+'.model.json');write(modelpath,m);inp=dest/(name+'.inp');manifestpath=export(modelpath,inp,modes=0)
    lines=inp.read_text().splitlines();first=next(i for i,s in enumerate(lines) if s.startswith('*STEP'))
    block=lines[first:];endload=next(i for i,s in enumerate(block) if s.startswith('*OUTPUT'));loadlines=block[2:endload]
    kind=spec['analysis'];material=spec.get('material','general_elastic')
    out=nonlinear_header(lines[:first],m,material,spec.get('radial',3),spec.get('circum',16))
    if spec.get('add_modes',False):
        out+=['*STEP, NAME=MODES, PERTURBATION','*FREQUENCY, EIGENSOLVER=LANCZOS, NORMALIZATION=MASS','6,','*OUTPUT, FIELD','*NODE OUTPUT, NSET=ALLNODES','U, UR','*END STEP']
    if kind=='LA':out+=['*STEP, NAME=C001, PERTURBATION','*STATIC']
    else:out+=['*STEP, NAME=C001, NLGEOM=YES, INC=500','*STATIC',f'0.01, 1., 1.e-8, {f(spec.get("max_step",.05))}']
    out+=loadlines
    out+=['*OUTPUT, FIELD, FREQUENCY=1','*NODE OUTPUT, NSET=ALLNODES','U, UR, RF, RM','*ELEMENT OUTPUT, ELSET=BEAMS','SF, SM, NFORC']
    if ports:out+=['*ELEMENT OUTPUT, ELSET=JOINTS','CU, CTF']
    if material!='general_elastic':out+=['*ELEMENT OUTPUT, ELSET=BEAMS, ALLSECTIONPTS','S, E, PE, PEEQ']
    if kind!='LA':out+=['*OUTPUT, HISTORY, FREQUENCY=1','*ENERGY OUTPUT','ALLSE, ALLPD, ALLSD, ALLWK']
    out+=['*END STEP']
    if spec.get('add_buckle',False):
        assert kind=='LA','Buckle comparison requires zero-state perturbation reference'
                                                                              
        nm=int(spec.get('buckle_modes',6));nv=max(18,2*nm+6)
        out+=['*STEP, NAME=BUCKLE, PERTURBATION','*BUCKLE, EIGENSOLVER=SUBSPACE',f'{nm}, , {nv}, 400']+loadlines+['*OUTPUT, FIELD','*NODE OUTPUT, NSET=ALLNODES','U, UR','*END STEP']
    inp.write_text('\n'.join(out)+'\n',encoding='ascii')
    meta=json.loads(manifestpath.read_text(encoding='utf-8'));meta.update({'generic_exporter_load_note':meta.get('distributed_load_note',''),'distributed_load_note':m['metadata']['r9_load_contract'],'analysis':kind,'material':material,'cases':[{'id':spec['case'],'step':'C001'}],'spec':spec,'source_path':str(srcpath),'source_sha256':digest(srcpath),'source_element_mapping':mapping,'node_perturbations_m':pert.tolist(),'connector_ports':ports,'inp_sha256':digest(inp),'builder_sha256':digest(__file__),'protocol_sha256':digest(PROTOCOL)});write(manifestpath,meta)
    print(name,len(m['nodes']),len(m['elements']))

if __name__=='__main__':
    import argparse
    ap=argparse.ArgumentParser();ap.add_argument('specification',type=Path);ap.add_argument('--output-root',type=Path,required=True);ap.add_argument('--protocol',type=Path,required=True);a=ap.parse_args()
    ROOT=a.output_root.resolve();PROTOCOL=a.protocol.resolve();assert not ROOT.exists() and PROTOCOL.is_file()
    for spec in json.loads(a.specification.read_text(encoding='utf-8-sig')):build(spec)
