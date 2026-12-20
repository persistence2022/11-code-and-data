function [outcomes,contrasts,sequences] = study_information(destination,seeds,experiment)
arguments
    destination (1,1) string = ""
    seeds (1,:) double = 84001:84064
    experiment (1,1) string {mustBeMember(experiment,["information","crossed"])} = "information"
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
if experiment=="crossed"
    policies=["UpdatedARD","Complete","Earlier","DPOF","DPOFComplete","DPOFEarlier"];
else
    policies=["UpdatedARD","Complete","Earlier","FrozenARD","DPOF","Mass"];
end
pools=["Original","NewFamilies"];
outcomes=table(); sequences=table();
for pool=pools
    L=load(fullfile(root,'Results','DecisionData',pool+".mat"));
    C=L.C; S=L.S; P=L.P; P.GPOptions=gp_options();
    analysis_validate_catalogue(C);
    assert(P.MaxQueries==120 && P.MassTolerance_kg==1e-7 && P.GPOptions.RefreshEveryQueries==12);
    eligible=C.DiscoveryMask(:) & ~any(C.Applicable & C.BaseRatio>1+1e-10,2);
    oracle=analysis_make_replay_evaluator(C,S.truth,S.stageCosts);
    for seed=seeds
        if pool=="Original"
            start=analysis_initial_ids(C,eligible,seed);
        else
            start=confirmation_initial_ids(C,eligible,seed);
        end
        assert(numel(unique(C.Family(start)))==12);
        for policy=policies
            q=design_search(C,eligible,oracle,start,policy,P);
            assert(isequal(q.Index(1:12),start(:)));
            s=score_history(C,S.truth,eligible,P,q);
            meta=table(pool,policy,seed,'VariableNames',{'Task','Method','Seed'});
            outcomes=[outcomes;[meta,s]];
            sequences=[sequences;[meta(ones(height(q),1),:),q]];
            if ismember(policy,["UpdatedARD","FrozenARD","Mass"]) && ismember(seed,83001:83020)
                id=cellfun(@(h) h.Method==policy && h.Seed==seed,L.H);
                assert(nnz(id)==1 && isequal(q.Index,double(L.H{id}.IDs(:))));
            end
        end
        fprintf('%s  %d  %d searches\n',pool,seed,height(outcomes));
    end
end
if experiment=="crossed"
    contrasts=crossed(outcomes,pools,seeds);
else
    contrasts=paired(outcomes,policies,pools,seeds);
end
if destination~=""
    mkdir(destination);
    writetable(outcomes,fullfile(destination,'outcomes.csv'));
    writetable(contrasts,fullfile(destination,'contrasts.csv'));
    write_orders(sequences,fullfile(destination,'order.csv'));
end
end

function T=paired(R,policies,pools,seeds)
T=table(); n=numel(seeds);
rs=RandStream('mt19937ar','Seed',730183); draw=randi(rs,n,n,10000);
for pool=pools
    a=R(R.Task==pool & R.Method=="UpdatedARD",:);
    for other=policies(2:end)
        b=R(R.Task==pool & R.Method==other,:);
        assert(isequal(a.Seed,b.Seed,seeds(:)));
        for metric=["FirstOptimum","FirstFeasible","AfterFeasibility","QueryArea","OptimumReturned","Queries","Certified"]
            x=double(a.(metric)); y=double(b.(metric)); d=x-y;
            samples=sort(mean(reshape(d(draw),n,[]),1));
            ci=interp1(1:10000,samples,1+9999*[.025 .975]);
            row=table(pool,other,metric,mean(x),mean(y),mean(d),ci(1),ci(2),nnz(d<0),nnz(d==0),nnz(d>0), ...
                'VariableNames',{'Task','Comparator','Metric','UpdatedMean','OtherMean','Difference','Lower95','Upper95','Lower','Tied','Higher'});
            T=[T;row];
        end
    end
end
end

function T=crossed(R,pools,seeds)
T=table(); n=numel(seeds);
rs=RandStream('mt19937ar','Seed',730183); draw=randi(rs,n,n,10000);
for pool=pools
    subset=R(R.Task==pool,:);
    for restricted=["Complete","Earlier"]
        methods=["UpdatedARD",restricted,"DPOF","DPOF"+restricted];
        for metric=["FirstOptimum","FirstFeasible","AfterFeasibility","QueryArea","OptimumReturned","Queries","Certified"]
            x=zeros(n,4);
            for k=1:4
                t=subset(subset.Method==methods(k),:);
                assert(isequal(t.Seed,seeds(:)));
                x(:,k)=double(t.(metric));
            end
            for rule=["UpdatedARD","DPOF","Interaction"]
                if rule=="UpdatedARD"
                    a=x(:,1); b=x(:,2);
                elseif rule=="DPOF"
                    a=x(:,3); b=x(:,4);
                else
                    a=x(:,1)-x(:,2); b=x(:,3)-x(:,4);
                end
                d=a-b;
                samples=sort(mean(reshape(d(draw),n,[]),1));
                ci=interp1(1:10000,samples,1+9999*[.025 .975]);
                row=table(pool,rule,restricted,metric,mean(a),mean(b),mean(d),ci(1),ci(2),nnz(d<0),nnz(d==0),nnz(d>0), ...
                    'VariableNames',{'Task','Rule','Restriction','Metric','LeftMean','RightMean','Difference','Lower95','Upper95','Lower','Tied','Higher'});
                T=[T;row];
            end
        end
    end
end
end
