from pathlib import Path
import sys,json,csv
from odbAccess import openOdb
p=Path(sys.argv[1]);out=p.parent/'exports';odb=openOdb(str(p.with_suffix('.odb')),readOnly=True)
rows=[];shapes=[]
try:
 for step in ('MODES','BUCKLE'):
  if step not in odb.steps:continue
  for index in range(1,len(odb.steps[step].frames)):
   fr=odb.steps[step].frames[index]
   value=float(fr.frequency) if step=='MODES' else float(fr.description.split('EigenValue =')[-1])
   rows.append(dict(Step=step,Mode=fr.mode,Value=value))
   for v in fr.fieldOutputs['U'].values:
    try:a=v.dataDouble
    except Exception:a=v.data
    shapes.append(dict(Step=step,Mode=fr.mode,Node=v.nodeLabel,Ux=float(a[0]),Uy=float(a[1]),Uz=float(a[2])))
finally:odb.close()
for name,data in [('spectrum.csv',rows),('spectrum_shapes.csv',shapes)]:
 if data:
  with (out/name).open('w',newline='') as f:
   w=csv.DictWriter(f,list(data[0]));w.writeheader();w.writerows(data)
print(json.dumps(rows))
