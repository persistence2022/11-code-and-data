                                                                                  

                                                                               
                                                                                
   
from pathlib import Path
import argparse, csv, hashlib, json, math
import numpy as np

HERE = Path(__file__).resolve().parent
TOPOLOGIES = ['N','V','X1','X2','X3','Lambda']
PACKAGES = ['B00','B10','B01','B11']
SCREEN_NAMES = ['GrossNormalStress','CHS_Dt','PhysicalFullSpanSlenderness','ConditionalSLS','FrequencyGap','FrequencyFirst','ElasticBuckling10OverEta','FatigueLeg','FatigueBrace','FatigueCrossbar','FlangeBolt','FlangePlateBending','FlangePlateShear','GussetBolt','GussetCentralPlate','GussetCoverPlates']
SCALARS = ['SpecifiedMass_kg','PlateMass_kg','FullDynamicMass_kg','f1_Hz','EtaMinimum','MaximumApplicableRatio','Feasible','EarlierStagesPass','LateStabilityRejection']
METRICS = SCALARS + ['Ratio_'+n for n in SCREEN_NAMES]
sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
read=lambda p:json.loads(Path(p).read_text(encoding='utf-8-sig'))
def csvread(path):
    with Path(path).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def csvwrite(path,rows,fields=None):
    fields=fields or list(rows[0])
    with Path(path).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)
def truth(v):
    if v in (True,1,'1','true','True'):return True
    if v in (False,0,'0','false','False'):return False
    raise ValueError(f'Not a Boolean: {v!r}')
def within(path,root):
    p=path.resolve();assert p.is_relative_to(root.resolve()),p;return p
def verify_catalogue(designs,root,protocol):
                                                                              
    assert len(designs)==protocol['ExpectedCandidates'] and len({d['id'] for d in designs})==len(designs)
    families=sorted({d['family'] for d in designs});assert len(families)==48
    byfam={f:[d for d in designs if d['family']==f] for f in families}
    for f,ds in byfam.items():
        assert len(ds)==24 and {(d['topology'],d['connection_package']) for d in ds}=={(t,p) for t in TOPOLOGIES for p in PACKAGES}
        assert len({d['partition'] for d in ds})==1 and all(d['alpha']==1 for d in ds)
    assert sum(ds[0]['partition']=='discovery' for ds in byfam.values())==32
    assert sum(ds[0]['partition']=='fixed_test' for ds in byfam.values())==16
                                                                             
    for d in designs:assert (root/d['id']/'completion.json').is_file(),f"Incomplete catalogue: {d['id']}"
    evidence=[];receipts={}
    for d in designs:
        folder=within(root/d['id'],root);rp=folder/'completion.json';r=read(rp)
        assert r['Pass'] and r['CandidateID']==d['id'] and r['PhysicsIdentitySHA256']==protocol['PhysicsIdentitySHA256']
        files=r['Files'];files=[files] if isinstance(files,dict) else files
        expected={x['RelativePath'] for x in files};assert len(expected)==len(files)
        actual={p.relative_to(folder).as_posix() for p in folder.rglob('*') if p.is_file() and p!=rp}
        assert actual==expected,(d['id'],'recursive file inventory')
        for x in files:
            p=within(folder/x['RelativePath'],folder)
            assert p.stat().st_size==x['Bytes'] and sha(p)==x['SHA256'],p
        receipts[d['id']]=r
        evidence.append(dict(ID=d['id'],CompletionPath=str(rp),CompletionSHA256=sha(rp),InputSHA256=r['InputSHA256']))
    return receipts,evidence
def load_candidate(design,folder,receipt,protocol):
    s=read(folder/'summary.json');raw=csvread(folder/'screens.csv');st=csvread(folder/'stability.csv')
    assert s['id']==design['id'] and s['input_sha256']==receipt['InputSHA256'] and s['code_sha256']==protocol['PhysicsIdentitySHA256']
    assert s['completed_stage']==3 and s['completed_stages']==[0,1,2,3] and s['connection_input']['Alpha']==1
                                                                     
    normalized=dict(s['design']);conn=dict(normalized['connection']);conn.pop('plate_option');normalized['connection']=conn
    assert normalized==design,(design['id'],'input design mismatch')
    assert [r['Name'] for r in raw]==SCREEN_NAMES and len(st)==88 and s['total_case_count']==131
    applicable={r['Name']:truth(r['Applicable']) for r in raw}
    ratios={r['Name']:float(r['ExactRatio']) for r in raw}
    assert all(truth(r['Observed']) or not applicable[r['Name']] for r in raw)
    assert all(math.isfinite(v) for k,v in ratios.items() if applicable[k])
    mx=max(v for k,v in ratios.items() if applicable[k]);slack=protocol['AcceptanceRatioSlack']
    feasible=all(v<=1+slack for k,v in ratios.items() if applicable[k]);assert feasible==s['conditionally_feasible']
    early=all(float(r['ExactRatio'])<=1+slack for r in raw if truth(r['Applicable']) and int(r['SourceStage'])<3)
    etamin=min(float(r['EtaMin']) for r in st);assert math.isclose(etamin,s['eta_min'],rel_tol=1e-12)
    tied={r['Case'] for r in st if abs(float(r['EtaMin'])-etamin)<=protocol['EtaControlCaseRelativeTolerance']*abs(etamin)}
    aliases=csvread(folder/'ultimate_deduplication.csv')
    sourcecases=sorted({r['SourceCase'] for r in aliases if r['UniqueCase'] in tied})
    assert sourcecases and len({r['UniqueCase'] for r in aliases})==88
    active=sorted(k for k,v in ratios.items() if applicable[k] and abs(v-mx)<=protocol['MaximumRatioTieAbsoluteTolerance'])
    c=dict(ID=design['id'],Family=design['family'],Partition=design['partition'],Topology=design['topology'],Package=design['connection_package'],SpecifiedMass_kg=s['mass_kg'],PlateMass_kg=s['defined_plate_mass_kg'],FullDynamicMass_kg=s['full_model_dynamic_mass_kg'],f1_Hz=s['frequencies_hz'][0],EtaMinimum=etamin,MaximumApplicableRatio=mx,Feasible=int(feasible),EarlierStagesPass=int(early),LateStabilityRejection=int(early and ratios['ElasticBuckling10OverEta']>1+slack),ActiveScreens=';'.join(active),EtaControllingUniqueCases=';'.join(sorted(tied)),EtaControllingSourceCases=';'.join(sourcecases),BottomDiameter_m=design['bottom_diameter_m'],ShapeExponent=design['shape_exponent'],Panels=design['panel_count'],LegSectionsJSON=json.dumps(design['sections']['leg'],separators=(',',':')),BraceSectionsJSON=json.dumps(design['sections']['brace'],separators=(',',':')),CrossbarSectionsJSON=json.dumps(design['sections']['crossbar'],separators=(',',':')),ConnectionThicknessJSON=json.dumps(s['connection_thickness_mm'],separators=(',',':')),SourceSummarySHA256=sha(folder/'summary.json'),InputSHA256=s['input_sha256'],PhysicsIdentitySHA256=s['code_sha256'])
    for j,v in enumerate(s['frequencies_hz'],1):c['f'+str(j)+'_Hz']=v
    for j,v in enumerate(s['stage_cost_s']):c[f'Stage{j}_s']=v
    for name in SCREEN_NAMES:c['Ratio_'+name]=ratios[name] if applicable[name] else math.nan
    screenrows=[dict(ID=c['ID'],Family=c['Family'],Partition=c['Partition'],Topology=c['Topology'],Package=c['Package'],Name=r['Name'],SourceStage=int(r['SourceStage']),ExactRatio=ratios[r['Name']] if applicable[r['Name']] else math.nan,RawRatio=ratios[r['Name']],Applicable=applicable[r['Name']],Observed=truth(r['Observed']),Status=r['Status']) for r in raw]
    return c,screenrows
def best(rows):
    feasible=[r for r in rows if r['Feasible']]
    if feasible:return min(feasible,key=lambda r:(r['SpecifiedMass_kg'],r['ID'])),'minimum_mass_feasible'
    return min(rows,key=lambda r:(r['MaximumApplicableRatio'],r['SpecifiedMass_kg'],r['ID'])),'minimum_maximum_ratio_no_feasible'
def analysis_tables(candidates,protocol):
    by={(r['Family'],r['Topology'],r['Package']):r for r in candidates};families=sorted({r['Family'] for r in candidates})
    paired=[];interactions=[];transitions=[];familybest=[]
    for f in families:
        for t in TOPOLOGIES:
            r={p:by[f,t,p] for p in PACKAGES};partition=r['B00']['Partition']
            selected,rule=best(list(r.values()));familybest.append(dict(Family=f,Partition=partition,Topology=t,ID=selected['ID'],Package=selected['Package'],Rule=rule,Feasible=selected['Feasible'],SpecifiedMass_kg=selected['SpecifiedMass_kg'],MaximumApplicableRatio=selected['MaximumApplicableRatio'],EtaMinimum=selected['EtaMinimum'],ActiveScreens=selected['ActiveScreens']))
            for p in PACKAGES[1:]:
                transitions.append(dict(Family=f,Partition=partition,Topology=t,Contrast=p+'-B00',BaselineID=r['B00']['ID'],InterventionID=r[p]['ID'],BaselineActiveScreens=r['B00']['ActiveScreens'],InterventionActiveScreens=r[p]['ActiveScreens'],BaselineFeasible=r['B00']['Feasible'],InterventionFeasible=r[p]['Feasible'],EarlierStagesPass=r[p]['EarlierStagesPass'],LateStabilityRejection=r[p]['LateStabilityRejection']))
                for metric in METRICS:
                    a,b=r['B00'][metric],r[p][metric]
                    paired.append(dict(Family=f,Partition=partition,Topology=t,Contrast=p+'-B00',Metric=metric,Baseline=a,Intervention=b,Difference=b-a,Ratio=b/a if math.isfinite(a) and a!=0 else math.nan))
            for metric in METRICS:
                vals=[r[p][metric] for p in PACKAGES]
                interactions.append(dict(Family=f,Partition=partition,Topology=t,Metric=metric,B00=vals[0],B10=vals[1],B01=vals[2],B11=vals[3],Interaction=vals[3]-vals[1]-vals[2]+vals[0]))
    scopes={'all_48_descriptive':families,'search_32_primary':[f for f in families if by[f,'N','B00']['Partition']=='discovery'],'fixed_test_16_descriptive':[f for f in families if by[f,'N','B00']['Partition']=='fixed_test']}
    summary=[];boot=[]
    for scope,fs in scopes.items():
        for t in TOPOLOGIES:
            for p in PACKAGES:
                rr=[by[f,t,p] for f in fs];b,rule=best(rr)
                summary.append(dict(Scope=scope,Topology=t,Package=p,FamilyCount=len(fs),CandidateCount=len(rr),FeasibleCount=sum(x['Feasible'] for x in rr),FeasibleProportion=np.mean([x['Feasible'] for x in rr]),EarlierStagesPassCount=sum(x['EarlierStagesPass'] for x in rr),LateStabilityRejectionCount=sum(x['LateStabilityRejection'] for x in rr),MeanSpecifiedMass_kg=np.mean([x['SpecifiedMass_kg'] for x in rr]),MeanEta=np.mean([x['EtaMinimum'] for x in rr]),BestID=b['ID'],BestRule=rule,BestFeasibleMass_kg=b['SpecifiedMass_kg'] if b['Feasible'] else math.nan))
        rng=np.random.default_rng(protocol['FamilyBootstrap']['Seed']);draws=rng.integers(0,len(fs),(protocol['FamilyBootstrap']['Draws'],len(fs)))
        for t in ['ALL_SIX']+TOPOLOGIES:
            tops=TOPOLOGIES if t=='ALL_SIX' else [t]
            for contrast in protocol['PackageContrasts']+['B11-B10-B01+B00']:
                for metric in METRICS:
                    fam=[]
                    for f in fs:
                        values=[]
                        for tp in tops:
                            if contrast=='B11-B10-B01+B00':v=by[f,tp,'B11'][metric]-by[f,tp,'B10'][metric]-by[f,tp,'B01'][metric]+by[f,tp,'B00'][metric]
                            else:v=by[f,tp,contrast[:3]][metric]-by[f,tp,'B00'][metric]
                            if math.isfinite(v):values.append(v)
                        fam.append(float(np.mean(values)) if values else math.nan)
                    a=np.array(fam);valid=np.isfinite(a)
                    if valid.any():
                                                                                                          
                        samples=a[draws];counts=np.isfinite(samples).sum(axis=1)
                        means=np.divide(np.nansum(samples,axis=1),counts,out=np.full(len(counts),np.nan),where=counts>0)
                        ci=np.quantile(means[np.isfinite(means)],[.025,.975],method='linear');estimate=float(np.mean(a[valid]))
                    else:ci=[math.nan,math.nan];estimate=math.nan
                    boot.append(dict(Scope=scope,Topology=t,Contrast=contrast,Metric=metric,FamilyCount=len(fs),ApplicableFamilyCount=int(valid.sum()),MeanPairedDifference=estimate,Lower95=float(ci[0]),Upper95=float(ci[1]),Resamples=protocol['FamilyBootstrap']['Draws'],Seed=protocol['FamilyBootstrap']['Seed'],Interpretation='family reweighting within generated scope'))
    return dict(paired_package_effects=paired,factorial_interactions=interactions,form_summary=summary,family_form_best=familybest,family_bootstrap=boot,control_transitions=transitions)
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--designs',type=Path,required=True);ap.add_argument('--records-root',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);args=ap.parse_args()
    protocol=read(HERE/'analysis_protocol.json');assert not args.output.exists()
    designs=read(args.designs);receipts,evidence=verify_catalogue(designs,args.records_root,protocol)
    candidates=[];screens=[]
    for d in designs:
        c,s=load_candidate(d,args.records_root/d['id'],receipts[d['id']],protocol);candidates.append(c);screens.extend(s)
    assert len(screens)==1152*16
    tables=analysis_tables(candidates,protocol);tables.update(candidates=candidates,screens_long=screens)
    args.output.mkdir(parents=True)
    for name,rows in tables.items():csvwrite(args.output/(name+'.csv'),rows)
    (args.output/'source_evidence.json').write_text(json.dumps(evidence,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
    report=dict(SchemaVersion='complete-mechanics-summary',Pass=True,Complete=True,CandidateCount=len(candidates),ScreenRows=len(screens),FamilyCount=48,PrimaryDesignScope='search_32_primary',DescriptiveScopes=['all_48_descriptive','fixed_test_16_descriptive'],PhysicsIdentitySHA256=protocol['PhysicsIdentitySHA256'],DesignsPath=str(args.designs.resolve()),DesignsSHA256=sha(args.designs),RecordsRoot=str(args.records_root.resolve()),ProtocolSHA256=sha(HERE/'analysis_protocol.json'),SourceSHA256=sha(__file__),Evidence=[dict(Path=str(p.resolve()),SHA256=sha(p)) for p in sorted(args.output.iterdir()) if p.is_file()])
    (args.output/'run_report.json').write_text(json.dumps(report,indent=2,ensure_ascii=False)+'\n',encoding='utf-8');print(json.dumps({'Pass':True,'Output':str(args.output)}))
if __name__=='__main__':main()
