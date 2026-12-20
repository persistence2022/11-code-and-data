import csv
import math
import os
import sys
from pathlib import Path

for var in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[var]="1"
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"Code"/"Analysis"/"Audit"))
import matv5_numeric

TOL=1e-7
STARTS=range(86001,86065)
TARGETS=("Binary","Fraction","Excess")
NAMES=("Passes","Hits","Certificates","FirstPass","FirstOptimum","Queries","Area")
def read(s):
    with (ROOT/"Results"/s).open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f))
def write(folder,name,cols,rows):
    with (folder/name).open("x",encoding="utf-8",newline="") as f:
        w=csv.writer(f,lineterminator="\n")
        w.writerow(cols)
        for row in rows:w.writerow([f"{v:.10g}" if isinstance(v,float) else v for v in row])

def covariance(X,forms):
    scale=X.std(axis=0,ddof=1)
    Z=(X-X.mean(axis=0))/np.where(scale<1e-12,1,scale)/7
    v=(Z*Z).sum(axis=1)
    d=np.maximum(v[:,None]+v[None,:]-2*Z@Z.T,0)
    t=np.sqrt(5*d)
    return (1+t+t*t/3)*np.exp(-t-(forms[:,None]!=forms[None,:]).astype(float))

class Oracle:

    def __init__(self,M,ind,order=(1,2,3)):
        self.r=np.asarray(M["S"]["truth"].rows())[ind]
        self.ap=np.asarray(M["C"]["Applicable"].rows(),dtype=bool)[ind]
        self.stage=np.asarray(M["C"]["ScreenStage"].vector())
        self.masks=[self.ap & (self.stage==k) for k in order]
    def query(self,i,target):
        for mask in self.masks:
            obs=self.r[i,mask[i]]
            assert np.all(np.isfinite(obs))
            bad=obs>1+1e-10
            if bad.any():
                if target=="Fraction":return False,float(bad.mean())
                if target=="Excess":return False,float(1-1/obs.max())
                return False,1.
        return True,0.

class Scalar:

    def __init__(self,K,cap):
        self.K=K
        self.W=np.empty((cap,len(K)))
        self.var=K.diagonal().copy()
        self.mu=np.zeros(len(K))
        self.ones=np.zeros(len(K))
        self.sum=self.ss=0.
        self.n=0
    def update(self,i,y):
        n=self.n
        w=self.W[n]
        denom=math.sqrt(self.var[i]+.03**2+1e-10)
        w[:]=(self.K[i]-self.W[:n,i]@self.W[:n])/denom
        self.mu+=w*((y-self.mu[i])/denom)
        self.ones+=w*((1.-self.ones[i])/denom)
        self.var-=w*w
        self.sum+=y
        self.ss+=y*y
        self.n+=1
    def score(self,a):
        n=self.n
        sd=math.sqrt(max(0,(self.ss-self.sum**2/n)/(n-1)))
        return (self.mu[a]-self.ones[a]*(self.sum/n))/max(sd,.1)-np.sqrt(np.maximum(self.var[a],1e-10))

def validate_model(K,ask,start):

    ids=np.array(start)
    others=np.setdiff1d(np.arange(len(K)),ids)
    for target in TARGETS:
        y=np.array([ask(i,target)[1] for i in start])
        model=Scalar(K,len(ids))
        for i,a in zip(ids,y):model.update(i,a)
        yz=(y-y.mean())/max(y.std(ddof=1),.1)
        train=K[np.ix_(ids,ids)]+np.eye(len(ids))*(.03**2+1e-10)
        cross=K[np.ix_(ids,others)]
        mu=cross.T@np.linalg.solve(train,yz)
        v=K.diagonal()[others]-np.sum(cross*np.linalg.solve(train,cross),axis=0)
        assert np.max(abs(mu-np.sqrt(np.maximum(v,1e-10))-model.score(others)))<1e-8

def select(m,K,ask,start,seed,cap,policy):

    active=np.arange(len(m))
    chosen=[]
    limit=math.inf
    rng=np.random.Generator(np.random.PCG64(seed+100000))
    target=policy.removesuffix("Prefix")
    model=Scalar(K,cap) if target in TARGETS else None
    for k in range(cap):
        if not len(active):break
        if k<len(start):i=start[k]
        else:
            a=active[:cap-k] if policy.endswith("Prefix") else active
            if target=="Mass":i=a[0]
            elif target=="Reverse":i=a[-1]
            elif target=="Random":i=a[rng.integers(len(a))]
            else:i=a[model.score(a).argmin()]
        assert i in active
        chosen.append(i)
        passed,y=ask(i,target)
        if model is not None:model.update(i,y)
        if passed:limit=min(limit,m[i]-TOL)
        active=active[active!=i]
        if k+1>=len(start):active=active[m[active]<limit]
    return np.array(chosen)

def evaluate(ids,cap,m,ok,best):
    ix=ids[:cap]
    assert len(ix)==len(set(ix))
    hit=np.where(ix==best)[0]
    found=np.where(ok[ix])[0]
    certified=int(np.count_nonzero(ix<=best)==best+1)
    assert certified or len(ix)==cap
    feasible=np.where(ok[ix],m[ix],np.inf)
    losses=1-m[best]/np.minimum.accumulate(np.r_[np.inf,feasible])
    area=(sum(losses[:-1])+(cap-len(ix))*losses[-1])/cap
    return (int(len(found)>0),len(hit),certified,int(found[0])+1 if found.size else cap,
            int(hit[0])+1 if hit.size else cap,len(ix),float(area))

def task(name,summary,pairs,records):
    rows=[r for r in read("MatchedDesign/candidates.csv") if r["Set"]==name and int(r["Eligible"])]
    rows.sort(key=lambda r:(float(r["Mass_kg"]),r["Design"]))
    ind=np.array([int(r["Index"])-1 for r in rows])
    lookup={int(i+1):j for j,i in enumerate(ind)}
    m=np.array([float(r["Mass_kg"]) for r in rows])
    M=matv5_numeric.load(ROOT/"Results"/"DecisionData"/(name+".mat"))
    X=np.array(M["C"]["FAugmented"].rows())[ind]
    assert X.shape==(len(m),49) and np.all(np.isfinite(X))
    assert np.max(abs(m-np.asarray(M["C"]["Mass"].vector())[ind]))<1e-6
    assert np.all(np.asarray(M["C"]["DiscoveryMask"].vector())[ind])
    K=covariance(X,np.array([r["Form"] for r in rows]))
    ask=Oracle(M,ind).query
    alt=Oracle(M,ind,(1,3,2)).query
    old={}
    starts={}
    for r in read("CertificatePolicy/order.csv"):
        if r["Task"]!=name:continue
        seed=int(r["Seed"])
        ix=[lookup[int(i)] for i in r["Indices"].split()]
        assert starts.setdefault(seed,ix[:12])==ix[:12] and len(set(ix[:12]))==12
        old[seed,int(r["Cap"]),r["Method"]]=np.array(ix)
    assert set(starts)==set(STARTS)
    caps=sorted({(len(m)*p+99)//100 for p in (10,20,30,40,60)}|{k[1] for k in old})
    policies=("Mass","ReversePrefix","RandomPrefix","BinaryPrefix","FractionPrefix","ExcessPrefix",*TARGETS)
    validate_model(K,ask,starts[86001])
    validate_model(K,alt,starts[86001])
    paths={}
    for seed in STARTS:
        for p in policies:
            for c in (caps if p.endswith("Prefix") else [max(caps)]):
                ix=select(m,K,ask,starts[seed],seed,c,p)
                paths[seed,c,p]=ix

        for p in TARGETS:
            ix=select(m,K,alt,starts[seed],seed,120,p)
            if p=="Binary":assert np.array_equal(ix,paths[seed,max(caps),p][:120])
            paths[seed,120,p+"132"]=ix
        if seed%8==0:print(name,seed,flush=True)

    ok=np.array([int(r["Feasible"]) for r in rows],bool)
    assert all(ask(i,"Binary")[0]==ok[i] for i in range(len(m)))
    best=int(np.argmax(ok))
    assert ok[best] and np.sum(abs(m-m[best])<=TOL)==1
    assert all(alt(i,"Binary")[0]==ok[i] for i in range(len(m)))
    boot=np.random.Generator(np.random.PCG64(96001)).integers(64,size=(10000,64))
    for c in caps:
        result={}
        imported=sorted({k[2] for k in old if k[1]==c and k[2]!="Mass"})
        extra=[p+"132" for p in TARGETS] if c==120 else []
        for p in [*policies,*imported,*extra]:
            vv=[]
            for seed in STARTS:
                if p in imported:ix=old[seed,c,p]
                else:ix=paths[seed,c if p.endswith("Prefix") or p in extra else max(caps),p][:c]
                if p=="Mass" and (seed,c,p) in old: assert np.array_equal(ix,old[seed,c,p])
                v=evaluate(ix,c,m,ok,best)
                if p=="Mass" or p.endswith("Prefix"):
                    required=best+1+sum(i>best for i in starts[seed])
                    assert bool(v[2])==(required<=c)
                records.append((name,c,p,seed,*v))
                vv.append(v)
            a=np.array(vv)
            result[p]=a
            summary.append((name,c,p,*a[:,:3].sum(0),*a[:,3:].mean(0)))
        comparisons=[("Fraction","Binary"),("Excess","Binary"),("FractionPrefix","BinaryPrefix"),
                     ("ExcessPrefix","BinaryPrefix"),("ExcessPrefix","ReversePrefix"),
                     ("ExcessPrefix","RandomPrefix"),("ExcessPrefix","Excess"),("FractionPrefix","ReversePrefix"),
                     ("FractionPrefix","RandomPrefix"),("FractionPrefix","Fraction"),("Excess","Fraction")]
        if c==120: comparisons.extend([("Fraction132","Fraction"),("Excess132","Excess"),
                                       ("Fraction132","Binary132"),("Excess132","Binary132")])
        if imported:comparisons.extend([("ReversePrefix","UpdatedARDPrefix"),("ReversePrefix","DPOFPrefix"),
                                        ("Excess","UpdatedARD"),("Binary","UpdatedARD"),("Fraction","UpdatedARD"),("Fraction","DPOF")])
        for left,right in comparisons:
            delta=result[left]-result[right]
            for h in (4,5,6):
                v=delta[:,h]
                lo,hi=np.percentile(v[boot].mean(axis=1),[2.5,97.5])
                pairs.append((name,c,left,right,NAMES[h],v.mean(),lo,hi,int((v<0).sum()),int((v==0).sum()),int((v>0).sum())))

if __name__=="__main__":
    if len(sys.argv)!=2 or not __debug__:raise SystemExit("python -B benchmark.py NEW_OUTPUT")
    dest=Path(sys.argv[1])
    dest.mkdir(exist_ok=False)
    S,P,R=[],[],[]
    for taskname in ["Original","NewFamilies"]:task(taskname,S,P,R)
    write(dest,"summary.csv",["Task","Cap","Policy",*NAMES],S)
    write(dest,"paired.csv",["Task","Cap","Left","Right","Metric","Difference","Lower95","Upper95","Lower","Tied","Higher"],P)
    write(dest,"runs.csv",["Task","Cap","Policy","Seed",*NAMES],R)
    print("Completed",len(R),"run-budget records.")
