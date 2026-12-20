function report=analysis_generate_inputs(configPath,newOutputDirectory)
                                                                            
G=analysis_read_json(configPath);
assert(isfield(G,'InputGenerationApproved')&&G.InputGenerationApproved,'Analysis:Freeze','Input generation is not released');
assert(~isfolder(newOutputDirectory),'Analysis:Overwrite','Output directory already exists');
root=fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
basePath=fullfile(root,G.BaseDesignRelativePath);base=analysis_read_json(basePath);
assert(strcmpi(analysis_hash_file(basePath),G.BaseDesignSHA256),'Analysis:Identity','Base design changed');
assert(G.Families>G.TestFamilies&&G.TestFamilies>=1&&numel(G.TopologyOrder)==6);
assert(isequal(string(G.PackageOrder(:)),["B00";"B10";"B01";"B11"]));
n=G.Families;p=8;stream=RandStream('mt19937ar','Seed',G.GenerationSeed);u=zeros(n,p);
for j=1:p,u(:,j)=((randperm(stream,n)'-1)+rand(stream,n,1))/n;end
split=RandStream('mt19937ar','Seed',G.SplitSeed);ord=randperm(split,n);test=sort(ord(1:G.TestFamilies));
fields=["BottomDiameter_m","ShapeExponent","LegThicknessScale","BraceDiameter_m","BraceThickness_m","CrossbarDiameter_m","CrossbarThickness_m"];
for field=fields,assert(numel(G.Bounds.(field))==2&&G.Bounds.(field)(2)>G.Bounds.(field)(1));end
B=G.Bounds;panels=reshape(B.Panels,1,[]);assert(all(diff(panels)==1));
rows=cell(n,1);designs=cell(n*24,1);k=0;signatures=strings(n,1);
for i=1:n
 d=base;d.family=sprintf('S2F%03d',i);d.partition='discovery';if ismember(i,test),d.partition='fixed_test';end
 d.bottom_diameter_m=interp(B.BottomDiameter_m,u(i,1));d.shape_exponent=interp(B.ShapeExponent,u(i,2));
 d.panel_count=panels(1)+min(numel(panels)-1,floor(numel(panels)*u(i,3)));
 legScale=interp(B.LegThicknessScale,u(i,4));
 bd=round(interp(B.BraceDiameter_m,u(i,5))*100)/100;bt=round(interp(B.BraceThickness_m,u(i,6))*1000)/1000;
 cd=round(interp(B.CrossbarDiameter_m,u(i,7))*100)/100;ct=round(interp(B.CrossbarThickness_m,u(i,8))*1000)/1000;
 z=((1:d.panel_count)'-.5)/d.panel_count;t=.024*ones(d.panel_count,1);t(z<.625)=.028;t(z<.25)=.032;
 d.sections.leg=[.97*ones(d.panel_count,1),round(t*legScale*1000)/1000];d.sections.brace=[bd bt];d.sections.crossbar=[cd ct];
 d.leg_thickness_scale_input=legScale;d.alpha=G.Alpha;d.joint_axes=G.JointAxes;
 d.connection.flange_bolt_count=32;d.connection.gusset_set='18_6';
 d.study_role='Accepted fixed input design; regenerated after inspection, not a new independent sample';
 signatures(i)=signature(d);
 rows{i}=struct('Family',d.family,'Partition',d.partition,'BottomDiameter_m',d.bottom_diameter_m,...
  'ShapeExponent',d.shape_exponent,'Panels',d.panel_count,'LegThicknessScale',legScale,...
  'BraceD_m',bd,'BraceT_m',bt,'CrossD_m',cd,'CrossT_m',ct);
 for topo=reshape(string(G.TopologyOrder),1,[])
  for pack=reshape(string(G.PackageOrder),1,[])
   package=G.Packages.(pack);d.topology=char(topo);d.connection_package=char(pack);d.id=char(d.family+"_"+topo+"_"+pack);
   names=["dtj_central_t_mm","dtj_cover_t_mm","ctj_central_t_mm","ctj_cover_t_mm"];
   for field=names,d.connection.(field)=package.(field);end
   k=k+1;designs{k}=d;
  end
 end
end
assert(numel(unique(signatures))==n,'Analysis:Duplicate','Repeated realized geometry/member family');
oldSignatures=strings(0,1);
for j=1:numel(G.DevelopmentDesigns)
 file=fullfile(root,G.DevelopmentDesigns(j).RelativePath);
 assert(strcmpi(analysis_hash_file(file),G.DevelopmentDesigns(j).SHA256));
 old=analysis_read_json(file);for i=1:numel(old),oldSignatures(end+1)=signature(old(i));end            
end
assert(~any(ismember(signatures,oldSignatures)),'Analysis:Duplicate','New input exactly repeats development geometry/member family');
D=vertcat(designs{:});assert(numel(unique(string({D.id})))==n*24);
mkdir(newOutputDirectory);analysis_write_json_new(fullfile(newOutputDirectory,'designs.json'),D);
writetable(struct2table(vertcat(rows{:})),fullfile(newOutputDirectory,'families.csv'));
writematrix(u,fullfile(newOutputDirectory,'latin_hypercube_unit.csv'));
report=struct('Pass',true,'NoResponsesRead',true,'NewFESolves',0,'Families',n,'Candidates',numel(D),...
 'DiscoveryFamilies',n-G.TestFamilies,'FixedTestFamilies',G.TestFamilies,'DevelopmentExactOverlap',0,...
 'GeneratorSHA256',analysis_hash_file(mfilename('fullpath')+".m"),'ConfigSHA256',analysis_hash_file(configPath),...
 'DesignsSHA256',analysis_hash_file(fullfile(newOutputDirectory,'designs.json')),...
 'FamilySignatures',signatures,'Scope','New input-only LHS; no new response has been used to choose inputs.');
analysis_write_json_new(fullfile(newOutputDirectory,'generation_report.json'),report);
end
function x=interp(bounds,u),x=bounds(1)+(bounds(2)-bounds(1))*u;end
function s=signature(d)
v=[d.bottom_diameter_m,d.shape_exponent,d.panel_count,reshape(d.sections.leg,1,[]),reshape(d.sections.brace,1,[]),reshape(d.sections.crossbar,1,[])];
s=string(sprintf('%.17g,',v));
end
