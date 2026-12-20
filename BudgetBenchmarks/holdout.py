from benchmark import ROOT, TOL, TARGETS, NAMES, Path, sys, np, read, write, matv5_numeric
from benchmark import Oracle, covariance, select, evaluate, validate_model

def run(dest):
    dest.mkdir(exist_ok=False)
    rows=[r for r in read("MatchedDesign/candidates.csv") if r["Set"]=="FixedTest" and int(r["Eligible"])]
    rows.sort(key=lambda r:(float(r["Mass_kg"]),r["Design"]))
    ind=np.array([int(r["Index"])-1 for r in rows])
    m=np.array([float(r["Mass_kg"]) for r in rows])
    M=matv5_numeric.load(ROOT/"Results"/"DecisionData"/"Original.mat")
    X=np.array(M["C"]["FAugmented"].rows())[ind]
    assert X.shape==(324,49) and np.all(np.isfinite(X))
    assert np.max(abs(m-np.asarray(M["C"]["Mass"].vector())[ind]))<1e-6
    assert np.all(np.asarray(M["C"]["TestMask"].vector())[ind])
    assert not np.any(np.asarray(M["C"]["DiscoveryMask"].vector())[ind])
    K=covariance(X,np.array([r["Form"] for r in rows]))
    ask=Oracle(M,ind).query
    policies=("Mass","ReversePrefix","RandomPrefix",*TARGETS)
    paths={}
    seeds=range(87001,87065)
    for seed in seeds:
        rng=np.random.Generator(np.random.PCG64(seed))
        start=rng.choice(len(m),12,replace=False)
        if seed==87001:validate_model(K,ask,start)
        for policy in policies:
            ix=select(m,K,ask,start,seed,120,policy)
            assert np.array_equal(ix[:12],start)
            paths[seed,policy]=ix
    ok=np.array([int(r["Feasible"]) for r in rows],bool)
    assert all(ask(i,"Binary")[0]==ok[i] for i in range(len(m)))
    best=int(np.argmax(ok))
    assert ok[best] and np.sum(abs(m-m[best])<=TOL)==1
    print("Eligible",len(m),"Best rank",best+1,"ID",rows[best]["Design"])
    result={}
    records=[]
    summary=[]
    pairs=[]
    for p in policies:
        vv=[]
        for seed in seeds:
            ix=paths[seed,p]
            v=evaluate(ix,120,m,ok,best)
            vv.append(v)
            records.append(("FixedTest",120,p,seed,*v))
        a=np.array(vv)
        result[p]=a
        summary.append(("FixedTest",120,p,*a[:,:3].sum(0),*a[:,3:].mean(0)))
    boot=np.random.Generator(np.random.PCG64(97001)).integers(64,size=(10000,64))
    for left,right in [("Fraction","Binary"),("Excess","Binary"),("Excess","Fraction")]:
        delta=result[left]-result[right]
        for h in (4,5,6):
            v=delta[:,h]
            lo,hi=np.percentile(v[boot].mean(axis=1),[2.5,97.5])
            pairs.append(("FixedTest",120,left,right,NAMES[h],v.mean(),lo,hi,int((v<0).sum()),int((v==0).sum()),int((v>0).sum())))
    write(dest,"summary.csv",["Task","Cap","Policy",*NAMES],summary)
    write(dest,"paired.csv",["Task","Cap","Left","Right","Metric","Difference","Lower95","Upper95","Lower","Tied","Higher"],pairs)
    write(dest,"runs.csv",["Task","Cap","Policy","Seed",*NAMES],records)

if __name__=="__main__":
    if len(sys.argv)!=2 or not __debug__:raise SystemExit("python -B holdout.py NEW_OUTPUT")
    run(Path(sys.argv[1]))
