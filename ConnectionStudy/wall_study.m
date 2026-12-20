function wall_study(archive,destination,tasks)
if nargin < 3, tasks = 1:65; end
assert(all(ismember(tasks,1:65)));
root = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(archive,'Code','Computation'),'-begin');
maxNumCompThreads(2);
config = initialize_computation(destination);
assert(config.alpha == 1 && ~config.stop_on_exact_failure);
designs = [jsondecode(fileread(fullfile(root,'Records','TowerDesigns.json'))); ...
           jsondecode(fileread(fullfile(root,'Records','NewDesigns.json')))];
anchors = ["S2F046_X1_B01","S2F038_X2_B11","S2F023_X3_B11","S2F022_X3_B11","S2F008_X1_B00", ...
           "S2F019_X1_B00","S2F020_X3_B00","S2F029_X1_B11","S2F009_X1_B01", ...
           "CF004_X1_B00","CF004_X2_B11","CF019_X1_B11","CF018_X1_B00"];
delta = [-4,-2,0,2,4];
for i = tasks(:)'
    ref = anchors(ceil(i/5));
    offset = delta(mod(i-1,5)+1);
    d = designs(strcmp({designs.id},ref));
    assert(isscalar(d));
    d.sections.leg(:,2) = (round(1000*d.sections.leg(:,2))+offset)/1000;
    assert(all(d.sections.leg(:,2)>0));
    d.id = sprintf('Wall%02d',i);
    switch string(d.connection_package)
        case "B00", option = 'baseline';
        case "B01", option = 'cover130';
        case "B10", option = 'central130';
        case "B11", option = 'both130';
    end
    [record,state] = evaluate_candidate(d,option,config,0:3);
    assert(all(record.screens.Observed) && all(state.completed));
    actions = state.result.EndActions;
    ports = state.meta.layout.Flanges;
    reference = state.meta.connectionChecks.FlangeCases;
    cases = string(actions.Case);
    chosen = (startsWith(cases,'HUBSRC_') | contains(cases,'CUT_ULS_')) & ...
             ismember(actions.Element,ports.Element) & actions.End==2;
    a = actions(chosen,:);
    assert(all(ports.End==2) && height(a)==height(reference));
    assert(all([state.model.elements(ports.Element).outer_diameter_m]==.97));
    assert(state.meta.layout.FlangeBoltCount==32);
    a = sortrows(a,{'Element','Case'});
    reference = sortrows(reference,{'Element','Case'});
    assert(isequal(string(a.Case),string(reference.Case)) && isequal(a.Element,reference.Element));
    a.BoltInteraction = reference.BoltInteraction;
    a.Tension = reference.BoltTension_N;
    a.Shear = reference.BoltShear_N;
    row = table(ref,offset,record.mass_kg,height(ports), ...
        'VariableNames',{'Anchor','Offset_mm','Mass_kg','Flanges'});
    row = [row,array2table(record.screens.ExactRatio','VariableNames',cellstr(record.screens.Name))];
    writetable(a,fullfile(destination,d.id,'actions.csv'));
    writetable(row,fullfile(destination,d.id,'ratios.csv'));
    clear record state
end
end
