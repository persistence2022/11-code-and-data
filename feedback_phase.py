import csv
import sys
from pathlib import Path

BASE=Path(__file__).resolve().parent
sys.path.insert(0,str(BASE/"BudgetBenchmarks"))
from benchmark import TOL, NAMES, Oracle, Scalar, covariance, evaluate, matv5_numeric, np, read, write

CAP=120
PAIRS=(("Binary","Binary"),("Binary","Fraction"),("Fraction","Binary"),("Fraction","Fraction"))
PHASES=("Binary","BinaryToFraction","FractionToBinary","Fraction")

def select_by_phase(m,K,ask,start,pre,post):
    models={name:Scalar(K,CAP) for name in ("Binary","Fraction")}
    active=np.arange(len(m))
    limit=np.inf
    ids=[]
    for step in range(CAP):
        if not len(active):
            break
        if step<len(start):
            i=start[step]
        else:
            phase=pre if np.isinf(limit) else post
            values=models[phase].score(active)
            if phase=="Binary" and np.isinf(limit):
                assert np.allclose(values,-np.sqrt(np.maximum(models[phase].var[active],1e-10)),rtol=0,atol=1e-12)
            i=active[np.argmin(values)]
        assert i in active
        passed,fraction=ask(i,"Fraction")
        models["Binary"].update(i,float(not passed))
        models["Fraction"].update(i,fraction)
        ids.append(i)
        if passed:
            limit=min(limit,m[i]-TOL)
        active=active[active!=i]
        if step+1>=len(start):
            active=active[m[active]<limit]
    return np.asarray(ids)

def compare(task,records,summary,contrasts):
    test=task=="FixedTest"
    candidates=[r for r in read("MatchedDesign/candidates.csv") if r["Set"]==task and int(r["Eligible"])]
    candidates.sort(key=lambda r:(float(r["Mass_kg"]),r["Design"]))
    ind=np.array([int(r["Index"])-1 for r in candidates])
    lookup={i+1:j for j,i in enumerate(ind)}
    m=np.array([float(r["Mass_kg"]) for r in candidates])
    ok=np.array([int(r["Feasible"]) for r in candidates],bool)
    best=int(np.argmax(ok))
    assert ok[best] and np.sum(abs(m-m[best])<=TOL)==1
    data=matv5_numeric.load(BASE/"Results"/"DecisionData"/(("Original" if test else task)+".mat"))
    X=np.asarray(data["C"]["FAugmented"].rows())[ind]
    K=covariance(X,np.array([r["Form"] for r in candidates]))
    ask=Oracle(data,ind).query
    assert all(ask(i,"Binary")[0]==ok[i] for i in range(len(m)))
    starts={}
    if test:
        for seed in range(87001,87065):
            starts[seed]=np.random.Generator(np.random.PCG64(seed)).choice(len(m),12,replace=False)
    else:
        for row in read("CertificatePolicy/order.csv"):
            if row["Task"]==task:
                start=[lookup[int(i)] for i in row["Indices"].split()[:12]]
                assert starts.setdefault(int(row["Seed"]),start)==start
    assert len(starts)==64
    base=BASE/"BudgetBenchmarks"/("FixedResults" if test else "Results")/"runs.csv"
    with base.open(encoding="utf-8-sig",newline="") as f:
        ref={(int(r["Seed"]),r["Policy"]):[float(r[k]) for k in NAMES] for r in csv.DictReader(f) if r["Task"]==task and int(r["Cap"])==CAP}
    allv=[]
    for seed,start in sorted(starts.items()):
        initial=int(ok[start].any())
        paths=[]
        vals=[]
        for label,(first,second) in zip(PHASES,PAIRS):
            ix=select_by_phase(m,K,ask,start,first,second)
            assert np.array_equal(ix[:12],start)
            res=evaluate(ix,CAP,m,ok,best)
            if first==second:
                assert np.allclose(res,ref[seed,label],rtol=0,atol=1e-9)
            paths.append(ix)
            vals.append(res)
            records.append((task,seed,initial,int(best in start),label,*res," ".join(str(k+1) for k in ind[ix])))
        for l,h in ((0,1),(2,3)):
            assert vals[l][3]==vals[h][3]
            cutoff=max(12,vals[l][3])
            assert np.array_equal(paths[l][:cutoff],paths[h][:cutoff])
        if initial:
            assert np.array_equal(paths[0],paths[2]) and np.array_equal(paths[1],paths[3])
        allv.append((initial,vals))
    init=np.array([i for i,_ in allv],bool)
    vals=np.asarray([v for _,v in allv],float)
    for group,mask in (("All",np.ones(len(init),bool)),("InitialPass",init),("NoInitialPass",~init)):
        use=vals[mask]
        if not len(use):
            continue
        for label,x in zip(PHASES,use.transpose(1,0,2)):
            summary.append((task,group,len(use),label,*x[:,:3].sum(axis=0),*x[:,3:].mean(axis=0)))
    idx=np.random.Generator(np.random.PCG64(97001 if test else 96001)).integers(64,size=(10000,64))
    for a,b in [(3,0),(1,0),(3,2),(2,0),(3,1)]:
        for j in (1,3,4,6):
            diff=vals[:,a,j]-vals[:,b,j]
            lo,hi=np.percentile(diff[idx].mean(axis=1),[2.5,97.5])
            contrasts.append((task,PHASES[a],PHASES[b],NAMES[j],diff.mean(),lo,hi,int(sum(diff<0)),int(sum(diff==0)),int(sum(diff>0))))

def run(dest):
    dest.mkdir(exist_ok=False)
    rec,stats,contrasts=[],[],[]
    for task in ("Original","NewFamilies","FixedTest"):
        compare(task,rec,stats,contrasts)
    write(dest,"runs.csv",["Task","Seed","InitialPass","InitialOptimum","Policy",*NAMES,"Indices"],rec)
    write(dest,"summary.csv",["Task","Group","Starts","Policy",*NAMES],stats)
    write(dest,"paired.csv",["Task","Left","Right","Metric","Difference","Lower95","Upper95","Lower","Tied","Higher"],contrasts)

if __name__=="__main__":
    if len(sys.argv)!=2 or not __debug__:
        raise SystemExit("python -B feedback_phase.py NEW_DIRECTORY")
    run(Path(sys.argv[1]))
