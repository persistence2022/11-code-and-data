import sys
from pathlib import Path
from itertools import accumulate, product
from decimal import Decimal, ROUND_HALF_UP

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"BudgetBenchmarks"))
import benchmark as b
np=b.np

def admissible(prices,cash):
    limit=(1<<(cash+1))-1
    sums=1
    high=-1
    for j,(a,c,d) in enumerate(prices):
        if a<=cash and (high<0 or high+d<=cash):
            yield j
        if not sums:
            continue
        passes=(sums<<d)&limit
        high=max(high,passes.bit_length()-1)
        if high==cash:
            break
        sums=((sums<<a)|(sums<<c)|passes)&limit

def enumerate_decisions():
    states=checks=0
    for n in range(1,5):
        for prices in product(((1,2,3),(2,4,5)),repeat=n):
            patterns=[]
            for y in product(range(4),repeat=n):
                k=y.index(3) if 3 in y else n-1
                fees=[p[min(2,z)] for z,p in zip(y,prices)]
                patterns.append((k,sum(fees[:k+1]),fees))
            for cash in range(1,sum(x[2] for x in prices)+1):
                exact=[j for j,x in enumerate(prices) if x[0]<=cash and all(cost+fees[j]<=cash for k,cost,fees in patterns if k<j and cost<=cash)]
                assert exact==list(admissible(prices,cash))
                states+=1
                checks+=n
    return states,checks

def run(K,m,toll,outcomes,initial,cap,rule):
    n=len(m)
    model=b.Scalar(K,n)
    indices=[]
    live=np.arange(n)
    best=float('inf')
    cash=cap
    partial=0
    spent=[]
    while live.size:
        if len(indices)<len(initial):
            i=initial[len(indices)]
        elif rule=='Mass':
            i=live[0]
        else:
            if rule=='Stage':
                cand=live[list(admissible((toll[i] for i in live),cash))]
            elif rule=='Quote':
                mx=np.array([toll[i][2] for i in live])
                cum=np.cumsum(mx)
                k=int(np.searchsorted(cum,cash,side='right'))
                spare=cash-(int(cum[k-1]) if k else 0)
                cand=live[np.r_[np.arange(k),k+np.flatnonzero(mx[k:]<=spare)]]
            else:
                cand=live[[toll[i][0]<=cash for i in live]]
            if not len(cand):break
            i=cand[model.score(cand).argmin()]
        paid=0
        for j,due in enumerate(toll[i]):
            if due>cash:break
            paid=due
            passed,value=outcomes[i][j]
            if not passed or j==2:break
        cash-=paid
        if not paid or (passed and paid<toll[i][2]):
            partial=int(i)+1 if paid else 0
            break
        model.update(i,value)
        if passed:best=min(best,m[i])
        indices.append(i)
        spent.append(cap-cash)
        live=live[live!=i]
        if len(indices)>=len(initial):live=live[m[live]<best-b.TOL]
    return indices,spent,cap-cash,partial

def case(name):
    rows=[z for z in b.read('MatchedDesign/candidates.csv') if z['Set']==name and int(z['Eligible'])]
    rows.sort(key=lambda z:(float(z['Mass_kg']),z['Design']))
    ix=np.array([int(z['Index'])-1 for z in rows])
    rank={i+1:j for j,i in enumerate(ix)}
    m=np.array([float(z['Mass_kg']) for z in rows])
    form=np.array([z['Form'] for z in rows])
    obj=b.matv5_numeric.load(ROOT/'Results'/'DecisionData'/(name+'.mat'))
    C=obj['C']
    rates=[tuple(int((v*10).to_integral_value(rounding=ROUND_HALF_UP)) for v in accumulate(Decimal(str(a)) for a in row)) for row in C['PilotStageCost'].rows()]
    assert all(0<a<c<d for a,c,d in rates)
    tariff=dict(zip(('N','V','X1','X2','X3','Lambda'),rates))
    prices=[tariff[f] for f in form]
    K=b.covariance(np.array(C['FAugmented'].rows())[ix],form)
    oracle=b.Oracle(obj,ix)
    outcomes=[]
    realized=[]
    for i in range(len(m)):
        triplet=[]
        for mask in oracle.masks:
            a=oracle.r[i,mask[i]]
            if np.isfinite(a).all():
                bad=a>1+1e-10
                triplet.append((not bad.any(),float(bad.mean())))
            else:triplet.append(None)
        phase=next((j for j,q in enumerate(triplet) if q is not None and not q[0]),2)
        assert triplet[phase]==oracle.query(i,'Fraction')
        realized.append(prices[i][phase])
        outcomes.append(triplet)
    starts={}
    for z in b.read('CertificatePolicy/order.csv'):
        if z['Task']==name:
            init=[rank[int(i)] for i in z['Indices'].split()[:12]]
            assert starts.setdefault(int(z['Seed']),init)==init
    assert set(starts)==set(b.STARTS)
    k=next(i for i,r in enumerate(rows) if int(r['Feasible']))
    assert np.count_nonzero(abs(m-m[k])<=b.TOL)==1
    mandatory=set(range(k+1))
    allruns=[]
    summary=[]
    for pct in (20,25,30,40):
        cap=(pct*sum(x[2] for x in prices)+99)//100
        for rule in ('Mass','Free','Quote','Stage'):
            result=[]
            for seed in b.STARTS:
                init=starts[seed]
                seq,spent,total,part=run(K,m,prices,outcomes,init,cap,rule)
                minimum=sum(realized[i] for i in mandatory|set(init))
                hit=k in seq
                cert=mandatory.issubset(seq)
                assert len(seq)==len(set(seq)) and seq[:12]==init and total<=cap
                if rule in ('Mass','Stage'):assert cert==(minimum<=cap)
                if rule=='Mass' and cert:assert minimum==total
                discovery=spent[seq.index(k)] if hit else cap
                v=[int(minimum<=cap),int(hit),int(cert),discovery,total if cert else cap,int(part>0)]
                result.append(v)
                allruns.append([name,pct,cap,rule,seed,minimum,*v,total,int(ix[part-1]+1) if part else 0,' '.join(str(ix[q]+1) for q in seq)])
            a=np.array(result)
            summary.append([name,pct,cap,rule,*a[:,:3].sum(axis=0),*a[:,3:5].mean(axis=0),a[:,5].sum()])
    return allruns,summary,tariff

if __name__=='__main__':
    folder=Path(sys.argv[1])
    folder.mkdir(parents=True,exist_ok=False)
    enumerate_decisions()
    runs=[]
    totals=[]
    for task in ('Original','NewFamilies'):
        details,agg,rates=case(task)
        runs.extend(details)
        totals.extend(agg)
    b.write(folder,'tariffs.csv',['Form','Stage1','ThroughStage2','ThroughStage3'],[[key,*v] for key,v in rates.items()])
    fields='Task Percent Cap Rule Seed MinimumCharge Attainable Found Certified DiscoveryCapped CertificateCapped Interrupted Spent PartialIndex CompletedIndices'
    b.write(folder,'selections.csv',fields.split(),runs)
    b.write(folder,'summary.csv','Task Percent Cap Rule Attainable Found Certified DiscoveryCapped CertificateCapped Interrupted'.split(),totals)
