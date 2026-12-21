function wind_response(archive,root,destination,tasks,fullUnion)
here=fileparts(mfilename('fullpath'));
original=path; release=onCleanup(@()path(original));
assert(fullUnion || all(tasks<=18));
addpath(fullfile(archive,'Code','Computation'),'-begin');
maxNumCompThreads(2);
config=initialize_computation(destination);
assert(config.alpha==1 && ~config.stop_on_exact_failure);
if fullUnion
    addpath(fullfile(here,'CompleteUnion'),'-begin');
    clear candidate_wind
    assert(strcmp(which('candidate_wind'),fullfile(here,'CompleteUnion','candidate_wind.m')));
    config.projection='all_intersecting_members';
    config.projectionHash=file_sha256(which('candidate_wind'));
else
    clear candidate_wind
    assert(strcmp(which('candidate_wind'),fullfile(archive,'Code','Computation','Library','candidate_wind.m')));
end
designs=[jsondecode(fileread(fullfile(root,'Records','TowerDesigns.json'))); ...
         jsondecode(fileread(fullfile(root,'Records','NewDesigns.json')))];
T=readtable(fullfile(here,'selection.csv'),TextType='string');
for ix=tasks(:)'
    d=designs(strcmp({designs.id},T.Design(ix)));assert(isscalar(d));
    if T.Offset_mm(ix)~=0
        d.sections.leg(:,2)=(round(1000*d.sections.leg(:,2))+T.Offset_mm(ix))/1000;
        d.id=char(T.ID(ix));
    end
    switch string(d.connection_package)
        case "B00", option='baseline';
        case "B01", option='cover130';
        case "B10", option='central130';
        case "B11", option='both130';
    end
    [record,state]=evaluate_candidate(d,option,config,0:3);
    assert(all(record.screens.Observed)&&all(state.completed));
    panels=state.meta.wind.Panels;
    cases=state.meta.wind.Cases;
    P=table();
    for a=[0 45]
        sub=panels.Angle_deg==a;
        q=cases(cases.Yaw_deg==a & cases.WindSign==1 & cases.State=="CONDITIONAL_SLS",:);
        force=hypot(q.ExtraFx_N(1),q.ExtraFy_N(1));
        moment=hypot(q.ExtraMx_Nm(1),q.ExtraMy_Nm(1));
        P=[P; table(string(d.id),a,sum(panels.ProjectedUnionArea_m2(sub)),sum(panels.CharacteristicForce_N(sub)),force,moment,...
           'VariableNames',{'ID','Azimuth_deg','LatticeArea_m2','LatticeForce_N','AddedWindForce_N','AddedWindMoment_Nm'})];
    end
    writetable(P,fullfile(destination,d.id,'added_wind.csv'));
    writetable(panels,fullfile(destination,d.id,'panels.csv'));
    clear record state
end
end
