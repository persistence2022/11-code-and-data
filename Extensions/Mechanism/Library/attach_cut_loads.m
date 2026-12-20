function [model,audit] = attach_cut_loads(model,options)
                                                                 
                                                                  
                                                                           
                                                                  
                                                                              
                                                                        
                                                                             
o=load_defaults(options);source=jsondecode(fileread(o.source_file));
[wind,windAudit]=candidate_wind(model,o);
template=struct('id','','nodal',zeros(0,7),'gravity_m_s2',[0,0,0],...
 'gravity_groups',{{}},'element_loads_global_N_m',zeros(0,4));
newcases=repmat(template,0,1);original=model.cases;
diagnosticNames=["HUB_FX","HUB_FY","HUB_MZ","SELF_WEIGHT"];
for id=diagnosticNames
  j=find(strcmp({original.id},id),1);if isempty(j),continue;end
  c=template;fields=fieldnames(template);
  for k=1:numel(fields),if isfield(original(j),fields{k}),c.(fields{k})=original(j).(fields{k});end,end
  newcases(end+1)=c;            
end
caseRows=cell(2*numel(source.rows)*numel(wind)*numel(o.wind_signs),1);pos=0;
for isls=0:1
 for j=1:numel(source.rows)
  row=source.rows(j);lcIndex=find(strcmp({original.id},row.Case),1);
  assert(~isempty(lcIndex),'Computation:SourceCase','Missing A2 source case%s.',row.Case);
  lc=original(lcIndex);f0=[row.Fx_N,row.Fy_N,row.Fz_N];m0=[row.Mx_Nm,row.My_Nm,row.Mz_Nm];
  assert(size(lc.nodal,1)==1&&lc.nodal(1,1)==model.key_nodes.cut);
  assert(max(abs(lc.nodal(1,2:7)-[f0,m0]))<1e-6,'Computation:A2Identity','A2 source vector mismatch.');
  SF=row.SF;assert(SF>0);
  for ia=1:numel(wind)
   angle=wind(ia).angle_deg;Rz=[cosd(angle),-sind(angle),0;sind(angle),cosd(angle),0;0,0,1];
   divisor=1;factor=o.uls_wind_factor;state='ULS';
   if isls,divisor=SF;factor=o.sls_wind_factor;state='CONDITIONAL_SLS';end
   for sign=reshape(o.wind_signs,1,[])
    signLabel='P';if sign<0,signLabel='M';end
    c=template;prefix='CUT_ULS';if isls,prefix='CUT_SLS';end
    c.id=sprintf('%s_%02d_A%03d_W%s',prefix,j,angle,signLabel);
    loads=[(Rz*f0'/divisor)',(Rz*m0'/divisor)'];
    c.nodal=[model.key_nodes.cut,loads;wind(ia).nodal];
    c.nodal(2:end,2:7)=c.nodal(2:end,2:7)*factor*sign;
    c.gravity_m_s2=lc.gravity_m_s2/divisor;c.gravity_groups=lc.gravity_groups;
    c.element_loads_global_N_m=wind(ia).element_loads_global_N_m;
    c.element_loads_global_N_m(:,2:4)=c.element_loads_global_N_m(:,2:4)*factor*sign;
    newcases(end+1)=c;            
    pos=pos+1;caseRows{pos}={string(c.id),string(row.Case),string(row.DLC),string(state),angle,sign,SF,divisor,factor,...
       wind(ia).force_N(1)*factor*sign,wind(ia).force_N(2)*factor*sign,wind(ia).moment_Nm(1)*factor*sign,wind(ia).moment_Nm(2)*factor*sign};
   end
  end
 end
end
model.cases=newcases;
audit=windAudit;
audit.Cases=cell2table(vertcat(caseRows{:}),'VariableNames',{'Case','SourceCase','DLC','State','Yaw_deg','WindSign','SourceSF','InterfaceDivisor','AddedWindFactor','ExtraFx_N','ExtraFy_N','ExtraMx_Nm','ExtraMy_Nm'});
audit.contract='ULS rotates the complete signed interface force and moment together; lower gravity retains each A2 SF. Adds1.1*characteristic lattice+fixedTP scenario wind. Above87.5m wind/gravity not repeated.';
audit.sls_status='CONDITIONAL_SLS: divide each original A2 vector AND its lower-gravity acceleration by that rowSF; add characteristic wind1.0. Assumes rowSF is a common multiplier of the synchronous six-vector. DLCs remain extreme/abnormal where supplied; not an independently supplied operational serviceability load set.';
audit.direction_status='Two rotated interface/wind azimuth scenarios0/45. Default positive wind is not an all-sign or all-azimuth worst-case guarantee; use wind_signs[-1,1] for robustness.';
audit.original_numeric_loads_unchanged=true;
audit.input_source_file=o.source_file;
audit.total_cases=numel(model.cases);
audit.uls_cases=sum(audit.Cases.State=="ULS");audit.conditional_sls_cases=sum(audit.Cases.State=="CONDITIONAL_SLS");
model.metadata.r3_loading=rmfield(audit,{'Panels','Cases'});
end

