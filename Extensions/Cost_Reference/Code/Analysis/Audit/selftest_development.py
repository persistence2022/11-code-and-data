                                                                
from pathlib import Path
import argparse,datetime,json,math,traceback
from audit_common import Audit,NAN,mean,num,boolean,paired_interval,sha
from audit_benchmark import endpoint
from audit_transfer import metrics
from matv5_numeric import load,scalar,vector,rows

def main(out):
    out=Path(out).resolve()
    if out.exists():raise FileExistsError(out)
    out.mkdir(parents=True);a=Audit();report={'Pass':False,'ImplementationOnly':True,'NewFormalResponsesRead':0,'NewFits':0,'NewFESolves':0,'CreatedUTC':datetime.datetime.now(datetime.timezone.utc).isoformat()}
    try:
        t=[100,200,300];b=[NAN,200,100];c=[False,False,True]
        expected={50:(0,NAN,1,1,50),150:(1,NAN,1,1,100),200:(2,200,.5,1,200),250:(2,200,.5,.9,200),350:(3,100,0,250/350,300)}
        for cap,(q,m,l,auc,spent) in expected.items():
            e=endpoint(t,b,c,50,100,cap);a.row(e,dict(CompletedQueries=q,VerifiedMass_kg=m,NormalizedLoss=l,NormalizedLossAUC=auc,LastCompletedPaidCost_s=spent),'Analytic step function')
        a.row(endpoint([3000],[100],[True],50,100,2700),dict(CompletedQueries=0,HasVerifiedFeasible=False,MassCertificate=False,NormalizedLoss=1,NormalizedLossAUC=1,FirstCrossingOvershoot_s=300),'Overshoot cannot enter checkpoint')
        a.row(endpoint(t,[NAN]*3,[False]*3,50,NAN,350),dict(OracleReferenceDefined=False,NormalizedLoss=NAN,NormalizedLossAUC=NAN),'No oracle reference')
        a.row(endpoint(t,[NAN]*3,[False]*3,50,0,350),dict(OracleReferenceDefined=False,NormalizedLoss=NAN,NormalizedLossAUC=NAN),'Non-positive oracle reference')
        a.equal(paired_interval([2]*20,[list(range(20))]*2000)[1],2,'Constant paired CI exact')
        a.check(all(math.isnan(x) for x in paired_interval([NAN,1],[[0,1]])),'Undefined paired contrast retained')
        try:Audit().equal(1,2,'Intentional mutation')
        except AssertionError:pass
        else:raise AssertionError('Mutation was not rejected')
        report.update(Pass=True,Scope='Analytic endpoint, undefined outcome, overshoot, paired-interval and mutation checks; no dataset read')
    except Exception as e:report['Error']={'Type':type(e).__name__,'Message':str(e),'Traceback':traceback.format_exc()}
    report['Checks']=a.checks;report['InputFiles']=list(a.files.values());report['SourceFiles']=[dict(Name=p.name,SHA256=sha(p)) for p in sorted(Path(__file__).parent.glob('*.py'))];report['CompletedUTC']=datetime.datetime.now(datetime.timezone.utc).isoformat()
    (out/'report.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8');print(json.dumps({'Pass':report['Pass'],'Checks':a.checks,'Report':str(out/'report.json')},ensure_ascii=False))
    return 0 if report['Pass'] else 1

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',required=True);v=p.parse_args();raise SystemExit(main(v.out))
