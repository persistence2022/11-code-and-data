function [outcomes,contrasts,steps] = study_certificates(destination,seeds)
arguments
    destination (1,1) string = ""
    seeds (1,:) double = 86001:86064
end
assert(~isempty(seeds) && numel(unique(seeds))==numel(seeds));
assert(all(isfinite(seeds) & seeds==floor(seeds) & seeds>=0 & seeds<2^32));
if destination~=""
    assert(~isfolder(destination) && ~isfile(destination),'Choose a new output directory.');
end
root=fileparts(mfilename('fullpath'));
old=path; reset=onCleanup(@()path(old));
addpath(fullfile(root,'Code','Analysis','Core'),fullfile(root,'Code','Analysis','GP'), ...
    fullfile(root,'Extensions','Independent_Families','Frozen_Source'), ...
    fullfile(root,'Extensions','Cost_Reference','Comparator'));
rules=["Mass","UpdatedARD","DPOF","UpdatedARDPrefix","DPOFPrefix"];
pools=["Original","NewFamilies"]; tight=[214 65];
outcomes=table(); steps=table(); contrasts=table();
for j=1:2
    pool=pools(j); caps=[120 tight(j)];
    L=load(fullfile(root,'Results','DecisionData',pool+".mat"));
    C=L.C; S=L.S; P=L.P; P.GPOptions=gp_options();
    analysis_validate_catalogue(C);
    eligible=C.DiscoveryMask(:) & ~any(C.Applicable & C.BaseRatio>1+1e-10,2);
    oracle=analysis_make_replay_evaluator(C,S.truth,S.stageCosts);
    ok=eligible & all(~C.Applicable | S.truth<=1+1e-10,2);
    best=min(C.Mass(ok));
    assert(nnz(eligible & abs(C.Mass-best)<=P.MassTolerance_kg)==1);
    assert(nnz(eligible & C.Mass<=best)+12==tight(j));
    for seed=seeds
        if pool=="Original"
            start=analysis_initial_ids(C,eligible,seed);
        else
            start=confirmation_initial_ids(C,eligible,seed);
        end
        assert(numel(unique(C.Family(start)))==12);
        for policy=rules
            limited=endsWith(policy,"Prefix");
            if ~limited
                P.MaxQueries=max(caps);
                full=design_search(C,eligible,oracle,start,policy,P);
            end
            for cap=caps
                P.MaxQueries=cap;
                if limited
                    q=design_search(C,eligible,oracle,start,policy,P);
                else
                    q=full(1:min(cap,height(full)),:);
                end
                assert(isequal(q.Index(1:12),start(:)));
                x=score_history(C,S.truth,eligible,P,q);
                attainable=x.CertificateBound<=cap;
                if limited || policy=="Mass",assert(x.Certified==attainable);end
                if policy=="Mass" && attainable,assert(height(q)==x.CertificateBound);end
                if cap==120 && ismember(policy,["Mass","UpdatedARD"]) && ismember(seed,83001:83020)
                    id=cellfun(@(h) h.Method==policy && h.Seed==seed,L.H);
                    assert(nnz(id)==1 && isequal(q.Index,double(L.H{id}.IDs(:))));
                end
                meta=table(pool,policy,seed,cap,'VariableNames',{'Task','Method','Seed','Cap'});
                outcomes=[outcomes;[meta,x]];
                steps=[steps;[meta(ones(height(q),1),:),q]];
            end
        end
        fprintf('%s  %d  %d outcomes\n',pool,seed,height(outcomes));
    end
    n=numel(seeds);
    rs=RandStream('mt19937ar','Seed',730183); draw=randi(rs,n,n,10000);
    for cap=caps
        group=outcomes(outcomes.Task==pool & outcomes.Cap==cap,:);
        for base=["UpdatedARD","DPOF"]
            left=base+"Prefix"; a=group(group.Method==left,:);
            for right=[base,"Mass"]
                b=group(group.Method==right,:);
                assert(isequal(a.Seed,b.Seed,seeds(:)));
                for metric=["Certified","OptimumReturned","FeasibleReturned","FirstOptimum","FirstFeasible","QueryArea","Queries"]
                    x=double(a.(metric)); y=double(b.(metric)); d=x-y;
                    samples=sort(mean(reshape(d(draw),n,[]),1));
                    ci=interp1(1:10000,samples,1+9999*[.025 .975]);
                    row=table(pool,cap,left,right,metric,mean(x),mean(y),mean(d),ci(1),ci(2),nnz(d<0),nnz(d==0),nnz(d>0), ...
                        'VariableNames',{'Task','Cap','Method','Comparator','Metric','LeftMean','RightMean','Difference','Lower95','Upper95','Lower','Tied','Higher'});
                    contrasts=[contrasts;row];
                end
            end
        end
    end
end
if destination~=""
    mkdir(destination);
    writetable(outcomes,fullfile(destination,'outcomes.csv'));
    writetable(contrasts,fullfile(destination,'contrasts.csv'));
    write_orders(steps,fullfile(destination,'order.csv'));
end
end
