function plan=analysis_transfer_plan(C,seed)
                                                                       
                                                                      
fam=unique(string(C.Family(C.DiscoveryMask)));assert(numel(fam)==32);
stream=RandStream('mt19937ar','Seed',seed);fam=fam(randperm(stream,numel(fam)));
sourceFamilies=fam(1:24);adaptFamilies=fam(25:32);graphs=["N","V","X2","X3"];
packages=string(C.PackageOrder(:));assert(numel(packages)==4);rows=cell(24*4+8*2*4,1);k=0;
for r=1:24
 for g=1:4
  p=1+mod((r-1)+(g-1),4);use=find(string(C.Family)==sourceFamilies(r)&string(C.Topology)==graphs(g)&string(C.ConnectionPackage)==packages(p));
  assert(isscalar(use)&&C.DiscoveryMask(use));k=k+1;
  rows{k}=table("source",r,k,string(C.ID(use)),sourceFamilies(r),graphs(g),packages(p),...
   'VariableNames',{'Role','FamilyOrder','LabelOrder','ID','Family','Topology','ConnectionPackage'});
 end
end
order=0;
for r=1:8
 for graph=["X1","Lambda"]
  for package=reshape(packages,1,[])
   use=find(string(C.Family)==adaptFamilies(r)&string(C.Topology)==graph&string(C.ConnectionPackage)==package);
   assert(isscalar(use)&&C.DiscoveryMask(use));k=k+1;order=order+1;
   rows{k}=table("adaptation",r,order,string(C.ID(use)),adaptFamilies(r),graph,package,...
    'VariableNames',{'Role','FamilyOrder','LabelOrder','ID','Family','Topology','ConnectionPackage'});
  end
 end
end
plan=vertcat(rows{:});assert(height(plan)==160&&numel(unique(plan.ID))==160);
assert(isempty(intersect(sourceFamilies,adaptFamilies)));
for graph=graphs
 for package=reshape(packages,1,[])
  assert(sum(plan.Role=="source"&plan.Topology==graph&plan.ConnectionPackage==package)==6);
 end
end
end
