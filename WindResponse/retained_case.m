function retained_case(archive,models,destination,indices)
here=fileparts(mfilename('fullpath'));
original=path; release=onCleanup(@()path(original));
addpath(fullfile(archive,'Code','Computation'),'-begin');
config=initialize_computation(destination);
addpath(fullfile(here,'CompleteUnion'),'-begin');
clear candidate_wind
assert(strcmp(which('candidate_wind'),fullfile(here,'CompleteUnion','candidate_wind.m')));
data=readtable(fullfile(here,'retained_cases.csv'),TextType='string');
if ~isfolder(destination),mkdir(destination);end
for i=indices
    id=data.ID(i);
    if data.Set(i)=="NewFamilies"
        src=fullfile(models,'Extensions','Independent_Families','Data','Records',id);
    else
        src=fullfile(models,'Data','Computational','Records',id);
    end
    z=load(fullfile(src,'trace.mat'),'trace');
    model=z.trace.model;
    d=z.trace.record.design;
    assert(string(d.id)==id);
    [cat,opt]=connection_catalog(config.baseCatalog,d.connection,d.connection.plate_option);
    layout=connection_layout(model,opt,cat);
    sel=string({model.cases.id})==data.Case(i);
    assert(sum(sel)==1);
    model.cases=model.cases(sel);
    assert(startsWith(data.Case(i),"CUT_ULS"))
    angle=str2double(extractBetween(data.Case(i),"_A","_WP"));
    pre=solve_modes(model,"",6);
    assert(pre.Audit.max_modal_relative_residual<1e-7);
    o=load_defaults(struct('angles_deg',angle,'fundamental_frequency_hz',pre.Frequencies.Frequency_Hz(1),'preliminary_result',pre));
    wind=candidate_wind(model,o);
    new=model.cases;
    new.id=[new.id '_union'];
    assert(max(abs(new.nodal(2,2:7)-wind.nodal(1,2:7)*o.uls_wind_factor))<1e-5);
    assert(isequal(new.element_loads_global_N_m(:,1),wind.element_loads_global_N_m(:,1)));
    new.element_loads_global_N_m(:,2:4)=wind.element_loads_global_N_m(:,2:4)*o.uls_wind_factor;
    model.cases(2)=new;

    result=solve_structure(model,"",0);
    assert(result.Audit.max_static_relative_residual<1e-7);
    ratings=zeros(1,numel(model.cases));
    for j=1:numel(model.cases)
        use=string(result.EndActions.Case)==string(model.cases(j).id);
        checks=check_connections(model,result.EndActions(use,:),layout,cat);
        ratings(j)=checks.Ratios(checks.RatioNames==data.Check(i));
    end
    assert(abs(ratings(1)-data.Ratio(i))<1e-8);
    r=data(i,:);
    r.CompleteUnion=ratings(end);
    assert(~isfile(fullfile(destination,id+".csv")));
    writetable(r,fullfile(destination,id+".csv"));
    clear z result model
end
end