function report=connection_capacity_decomposition(baselinePath,modifiedPath,outputRoot)
                                                                          
assert(~isfolder(outputRoot));mkdir(outputRoot);b=load(baselinePath,'connection');b=b.connection;n=load(modifiedPath,'connection');n=n.connection;
assert(isequal(b.model.nodes,n.model.nodes)&&isequal(b.model.elements,n.model.elements));
assert(isequal(b.layout.Flanges(:,1:6),n.layout.Flanges(:,1:6))&&all(b.layout.Flanges.End==2));
assert(isequal(b.layout.GussetConnections(:,1:9),n.layout.GussetConnections(:,1:9)));
gb=rmfield(b.layout.Gussets,{'central_t_mm','cover_t_mm','plate_package_mass_kg'});
gn=rmfield(n.layout.Gussets,{'central_t_mm','cover_t_mm','plate_package_mass_kg'});assert(isequal(gb,gn));
R00=check_connections(b.model,b.EndActions,b.layout,b.catalog);
R10=check_connections(b.model,b.EndActions,n.layout,n.catalog);
R11=check_connections(n.model,n.EndActions,n.layout,n.catalog);
assert(max(abs(R00.Ratios(:)-b.ScreenRatios(:)))<1e-12&&max(abs(R11.Ratios(:)-n.ScreenRatios(:)))<1e-12);
keys={'Case','Element','Parent','Node','Detail'};
A=sortrows(R00.GussetCases,keys);B=sortrows(R10.GussetCases,keys);C=sortrows(R11.GussetCases,keys);
assert(isequal(A(:,keys),B(:,keys))&&isequal(A(:,keys),C(:,keys)));
assert(height(unique(A(:,keys)))==height(A));
fields={'CentralPlate','CoverPlates'};long=cell(2,1);envelopes=cell(2,1);maxClosure=0;
for j=1:2
 f=fields{j};a=A.(f);v=B.(f);c=C.(f);capacity=v-a;demand=c-v;total=c-a;
 residual=total-capacity-demand;maxClosure=max(maxClosure,max(abs(residual)));assert(all(abs(residual)<=1e-12*max(1,abs(total))));
 Q=A(:,keys);Q.Check=repmat(string(f),height(Q),1);Q.R00=a;Q.R10=v;Q.R11=c;
 Q.CapacityFirstChange=capacity;Q.DemandSecondChange=demand;Q.TotalChange=total;Q.IdentityResidual=residual;long{j}=Q;
 ea=max(a);ev=max(v);ec=max(c);ia=abs(a-ea)<=1e-9;iv=abs(v-ev)<=1e-9;ic=abs(c-ec)<=1e-9;
 keystrings=string(A.Case)+"|E"+A.Element+"|P"+A.Parent+"|N"+A.Node+"|"+string(A.Detail);
 envelopes{j}=table(string(f),ea,ev,ec,ev-ea,ec-ev,ec-ea,...
  strjoin(keystrings(ia),';'),strjoin(keystrings(iv),';'),strjoin(keystrings(ic),';'),~isequal(ia,ic),...
  'VariableNames',{'Check','R00','R10','R11','CapacityFirstChange','DemandSecondChange','TotalChange',...
  'BaselineControls','CapacityOnlyControls','ModifiedControls','ControllerSetChanged'});
end
local=vertcat(long{:});envelope=vertcat(envelopes{:});
writetable(local,fullfile(outputRoot,'connection_counterfactual_long.csv'));writetable(envelope,fullfile(outputRoot,'connection_counterfactual_envelopes.csv'));
                                                                             
writetable(b.EndActions,fullfile(outputRoot,'baseline_signed_end_actions.csv'));
writetable(n.EndActions,fullfile(outputRoot,'modified_signed_end_actions.csv'));
writetable(b.layout.GussetConnections,fullfile(outputRoot,'connection_endpoint_map.csv'));
report=struct('Pass',true,'BaselineID',b.CandidateID,'ModifiedID',n.CandidateID,'RowsPerCheck',height(A),...
 'MaximumLocalIdentityResidual',maxClosure,'OriginalRatiosRecovered',true,'AllFlangesEnd2',true,...
 'InputEvidence',struct('Path',{char(baselinePath),char(modifiedPath)},'SHA256',{file_sha256(baselinePath),file_sha256(modifiedPath)}),...
 'PathOrder','Change t0 to t1 with signed F0 fixed, then update to signed F1 under t1 capacity',...
 'Interpretation','Model-controlled exact ordered counterfactual; local and envelope changes retained separately; no experimentally calibrated joint stiffness or order-independent effect attribution');
write_json(fullfile(outputRoot,'run_report.json'),report);
end
