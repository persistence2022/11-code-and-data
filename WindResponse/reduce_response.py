import csv,json,sys
from pathlib import Path

def read(path):
    with path.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def write(path,rows):
    with path.open('x',encoding='utf-8',newline='') as f:
        out=csv.DictWriter(f,fieldnames=list(rows[0]))
        out.writeheader()
        out.writerows(rows)

def extract(paired,union,retained,destination):
    here=Path(__file__).resolve().parent
    chosen=read(here/'selection.csv')
    destination.mkdir(parents=True,exist_ok=False)
    assigned=[]
    complete=[]
    panels=[]
    wind=[]
    for i,row in enumerate(chosen):
        key=row['ID']
        folder=union/key
        out=dict(ID=key)
        raw=json.loads((folder/'summary.json').read_text(encoding='utf-8-sig'))
        assert raw['id']==key and raw['completed_stage']==3 and raw['unique_ultimate_case_count']==88
        out['Mass_kg']=raw['mass_kg']
        screens=read(folder/'screens.csv')
        assert len(screens)==16 and all(x['Observed']=='1' for x in screens)
        out.update({x['Name']:x['ExactRatio'] if int(x['Applicable']) else '' for x in screens})
        complete.append(out)
        if i<18:
            for name,case in [('Assigned',paired/key),('Complete',folder)]:
                for r in read(case/'added_wind.csv'):
                    assert r['ID']==key
                    wind.append(dict(Union=name,**r))
                for r in read(case/'panels.csv'):
                    keep=['Angle_deg','Panel','Zbottom_m','Ztop_m','ProjectedUnionArea_m2','Solidity','MuS','BetaUsed','CharacteristicForce_N']
                    panels.append(dict(ID=key,Union=name,**{k:r[k] for k in keep}))
            base=read(paired/key/'screens.csv')
            out=dict(ID=key)
            out.update({x['Name']:x['ExactRatio'] if int(x['Applicable']) else '' for x in base})
            assert all(x['Observed']=='1' for x in base)
            assigned.append(out)
    witness=[]
    for row in read(here/'retained_cases.csv'):
        line,=read(retained/(row['ID']+'.csv'))
        assert all(line[k]==row[k] for k in ['ID','Set','Check','Case'])
        witness.append(dict(ID=row['ID'],CompleteUnion=line['CompleteUnion']))
    for name,r in [('complete_ratios',complete),('assigned_ratios',assigned),('retained_ratios',witness),('wind',wind),('panels',panels)]:
        write(destination/(name+'.csv'),r)

if __name__=='__main__':
    extract(*(Path(x) for x in sys.argv[1:5]))
