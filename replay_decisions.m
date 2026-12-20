function metrics=replay_decisions(policy,seed)
arguments
    policy (1,1) string = ""
    seed (1,1) double = 83001
end
root=fileparts(mfilename('fullpath'));
p=path;reset=onCleanup(@()path(p));
addpath(fullfile(root,'Code','Analysis','Core'),fullfile(root,'Code','Analysis','GP'),fullfile(root,'Extensions','Independent_Families','Frozen_Source'));
assert(policy=="" || ismember(policy,["UpdatedARD","FrozenARD","Mass","Random","UpdatedGeometry"]))
assert(seed>=83001 && seed<=83020 && mod(seed,1)==0);
metrics=table();
for task=["Original","NewFamilies"]
    L=load(fullfile(root,'Results','DecisionData',task+".mat"));
    C=L.C; S=L.S; P=L.P; P.GPOptions=gp_options();
    analysis_validate_catalogue(C);
    eligible=C.DiscoveryMask & ~any(C.Applicable & C.BaseRatio>1+1e-10,2);
    feasible=C.DiscoveryMask & all(~C.Applicable | S.truth<=1+1e-10,2);
    opt=min(C.Mass(feasible)); k=find(feasible & C.Mass<=opt+P.MassTolerance_kg);
    assert(isscalar(k));
    necessary=eligible & C.Mass<opt-P.MassTolerance_kg; necessary(k)=true;
    for i=1:numel(L.H)
        h=L.H{i}; ids=double(h.IDs); time=h.Time;
        assert(all(eligible(ids)) && numel(unique(ids))==numel(ids) && all(diff(time)>0))
        if h.Method==policy && h.Seed==seed
            oracle=analysis_make_replay_evaluator(C,S.truth,S.stageCosts);
            if task=="Original"
                q=analysis_run_search(C,oracle,policy,seed,P);
            else
                q=confirmation_run_search(C,oracle,policy,seed,P);
            end
            n=min(numel(q.IDs),numel(ids));
            assert(isequal(q.IDs(1:n),ids(1:n)));
            disp([task policy "Common queries" string(n)])
        end
        m=C.Mass(ids); m(~feasible(ids))=Inf;
        loss=[1;max(0,1-opt./cummin(m))];
        endpoint=loss(1+nnz(time<=P.PrimaryBudget_s));
        area=dot(loss,diff([0;min(time,P.AUCBudget_s);P.AUCBudget_s]))/P.AUCBudget_s;
        q1=min([find(feasible(ids),1);P.MaxQueries]); q2=min([find(ids==k,1);P.MaxQueries]);
        floorN=nnz(necessary)+nnz(~necessary(ids(1:12)));
        certified=nnz(necessary(ids))==nnz(necessary);
        if certified,assert(numel(ids)>=floorN);end
        row=table(task,h.Method,h.Seed,q1,q2,q2-q1,endpoint,area,floorN,certified,'VariableNames',{'Task','Method','Seed','FirstFeasible','FirstOptimum','AfterFeasibility','Loss1800','LossArea2700','MinimumWithInitial','Certified'});
        metrics=[metrics;row];
    end
end
ref=readtable(fullfile(root,'Results','Discovery','discovery_by_seed.csv'),'TextType','string');
keys={'Task','Method','Seed'};ref=sortrows(ref,keys);metrics=sortrows(metrics,keys);
assert(isequal(metrics(:,keys),ref(:,keys)));
for col=["FirstFeasible","FirstOptimum","AfterFeasibility","Loss1800","LossArea2700","Certified"]
    assert(max(abs(metrics.(col)-ref.(col)))<1e-10);
end
cert=readtable(fullfile(root,'Results','Certification','certificate_counts.csv'),'TextType','string');
cert=sortrows(cert,{'Pool','Policy','Seed'});
assert(isequal(metrics.MinimumWithInitial,cert.MinWithInitialization));
rs=RandStream('mt19937ar','Seed',P.BootstrapSeed);draw=randi(rs,20,20,2000);
for task=["Original","NewFamilies"]
    u=metrics(metrics.Task==task & metrics.Method=="UpdatedARD",:);
    f=metrics(metrics.Task==task & metrics.Method=="FrozenARD",:);
    assert(isequal(u.Seed,f.Seed) && height(u)==20);
    for col=["Loss1800","LossArea2700","FirstOptimum","AfterFeasibility"]
        delta=u.(col)-f.(col);
        ci=interp1(1:2000,sort(mean(delta(draw),1)),1+1999*[.025 .975]);
        fprintf('%s  %s  UpdatedARD minus FrozenARD  %.8g  [%.8g, %.8g]\n',task,col,mean(delta),ci)
    end
    fprintf('%s  certificate lower bound with initialization  %d to %d\n',task,min(u.MinimumWithInitial),max(u.MinimumWithInitial))
end
end


