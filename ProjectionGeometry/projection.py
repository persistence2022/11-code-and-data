import argparse, csv, json, math, statistics
from pathlib import Path

def area(polys, bot, top):
    
    edges=[]; points={bot,top}
    for q in polys:
        for (x,y),(u,v) in zip(q,q[1:]+q[:1]):
            lo=max(bot,min(y,v)); hi=min(top,max(y,v))
            if hi-lo<1e-12: continue
            m=(u-x)/(v-y); c=x-m*y
            for a,b,s,r in edges:
                if abs(s-m)<1e-12: continue
                y0=(c-r)/(s-m)
                if max(a,lo)<y0<min(b,hi): points.add(y0)
            points.update((lo,hi)); edges.append((lo,hi,m,c))
    total=0; points=sorted(points)
    for z0,z1 in zip(points,points[1:]):
        if z1-z0<1e-10: continue
        zz=(z0+z1)*.5; ivals=[]
        for q in polys:
            xx=[x+(u-x)*(zz-y)/(v-y) for (x,y),(u,v) in zip(q,q[1:]+q[:1]) if min(y,v)<zz<max(y,v)]
            if xx: ivals.append((min(xx),max(xx)))
        last=-math.inf
        for l,r in sorted(ivals):
            total+=max(0,r-max(last,l))*(z1-z0); last=max(last,r)
    return total

def geometry(row, angle):

    n=row['panel_count']; db=row['bottom_diameter_m']; expo=row['shape_exponent']; H=81.9
    B=row['sections']['brace'][0]; C=row['sections']['crossbar'][0]; t=row['topology']
    assert row['panel_spacing']=='equal_height'
    z=[i*H/n for i in range(n+1)]
    D=[17+(db-17)*(1-h/H)**expo for h in z]

    def pos(j,k):
        return (D[j]*.5*math.sin(math.radians(45+90*k-angle)),z[j])
    polygons=[[] for i in range(n)]
    def make(a,b,d):
        x=b[0]-a[0]; y=b[1]-a[1]; L=math.hypot(x,y)
        if L<1e-10: return
        X=-d/2*y/L; Y=d/2*x/L
        polygons[i].append([(p[0]+s*X,p[1]+s*Y) for p,s in [(a,1),(b,1),(b,-1),(a,-1)]])
    for i in range(n):
        for k in range(4):
            a=pos(i,k); b=pos(i,k+1); c=pos(i+1,k+1); d=pos(i+1,k)

            make(a,d,row['sections']['leg'][i][0])
            if t in ('X1','X2','X3'):
                make(a,c,B); make(b,d,B)
            elif t=='N' or (t=='V' and k%2==0): make(a,c,B)
            elif t=='V': make(b,d,B)
            elif t=='Lambda':
                f=((d[0]+c[0])*.5,d[1]); make(a,f,B); make(b,f,B)
            else: raise ValueError(t)
            if t=='X3':
                r=D[i]/(D[i]+D[i+1])
                def mid(p,q): return tuple(x+r*(y-x) for x,y in zip(p,q))
                make(mid(a,d),mid(b,c),C)
            elif t!='X1': make(d,c,C)
    def mu(r):
        assert 0<r<=.5
        coef=[2.6,2.4,2.2,2.0,1.9] if angle==0 else [2.9,2.7,2.4,2.2,1.9]
        x=max(0,min(4,10*r-1)); j=min(3,int(x))
        return .8*(coef[j]+(x-j)*(coef[j+1]-coef[j]))
    allp=sum(polygons,[])
    panels=[]
    for j,p in enumerate(polygons):
        bot,top=z[j:j+2]


        touching=[q for q in allp if max(v for u,v in q)>bot and min(v for u,v in q)<top]
        own=area(p,bot,top); full=area(touching,bot,top)
        assert full>=own-1e-7 and own>0
        gross=(D[j]+D[j+1])*.5/(math.sqrt(2) if angle==0 else 1)*(top-bot)
        a=own/gross; b=full/gross
        panels.append([j+1,bot,top,own,full,100*(full/own-1),a,b,mu(a),mu(b),100*(mu(b)*full/(mu(a)*own)-1)])
    return panels

def main():
    parser=argparse.ArgumentParser(description="Projected area by elevation band")
    parser.add_argument('data',type=Path)
    parser.add_argument('--out',type=Path,required=True)
    args=parser.parse_args()
    with (args.data/'Results/MatchedDesign/candidates.csv').open(encoding='utf-8-sig',newline='') as f:
        c={r['Design']:r for r in csv.DictReader(f)}
    rows=[]
    for name in ['TowerDesigns','NewDesigns']:
        rows.extend(json.loads((args.data/'Records'/(name+'.json')).read_text(encoding='utf-8-sig')))
    assert set(c)=={r['id'] for r in rows}
    groups={}
    for row in rows:
        if int(c[row['id']]['Eligible']):
            groups.setdefault((row['family'],row['topology']),[]).append(row)
    bands=[]; totals=[]
    for (family,t),g in groups.items():
        assert len(g)==4
        row=next(r for r in g if r['connection_package']=='B00')
        for r in g:
            assert all(r[k]==row[k] for k in ['sections','shape_exponent','panel_count','bottom_diameter_m','panel_spacing'])
        for angle in (0,45):
            prefix=[c[row['id']]['Set'],family,t,row['id'],angle]
            p=geometry(row,angle)
            u=sum(z[3] for z in p); v=sum(z[4] for z in p)
            totals.append(prefix+[u,v,100*(v/u-1),max(z[6] for z in p),max(z[7] for z in p),max(z[10] for z in p)])
            bands.extend(prefix+z for z in p)
    summary=[]
    for t in ['N','V','Lambda','X1','X2','X3']:
        a=[r for r in totals if r[2]==t]; delta=[r[7] for r in a]
        summary.append([t,len(a)//2,len(a),min(delta),statistics.median(delta),max(delta),max(r[9] for r in a),max(r[10] for r in a)])

    args.out.mkdir(parents=True,exist_ok=False)
    def save(name,fields,values):
        with (args.out/name).open('x',encoding='utf-8-sig',newline='') as f:
            w=csv.writer(f); w.writerow(fields.split())
            for r in values:w.writerow([format(x,'.12g') if isinstance(x,float) else x for x in r])
    keys='Set Family Topology Representative Angle_deg '
    save('panels.csv',keys+'Panel Bottom_m Top_m PanelOnly_m2 FullUnion_m2 AreaDeltaPct Solidity0 Solidity1 Mu0 Mu1 PanelForceDeltaPct',bands)
    save('areas.csv',keys+'PanelOnly_m2 FullUnion_m2 AreaDeltaPct MaxSolidity0 MaxSolidity1 MaxPanelForceDeltaPct',totals)
    save('summary.csv','Topology Families AngleCases MinAreaDeltaPct MedianAreaDeltaPct MaxAreaDeltaPct MaxSolidity1 MaxPanelForceDeltaPct',summary)
if __name__=='__main__': main()
