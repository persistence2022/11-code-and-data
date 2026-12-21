function evaluate_reference(inputs,destination)
here = fileparts(mfilename('fullpath'));
library = fullfile(fileparts(here),'Code','Computation','Library');
assert(isfolder(library),'Place FatigueReference next to Code.');
old = path;
restore = onCleanup(@()path(old));
addpath(library);
assert(~isfolder(destination) && ~isfile(destination),'Supply a new output path.');
cfg = jsondecode(fileread(fullfile(inputs,'configuration.json')));
ctx = cfg.fatigue;
assert(ctx.damage_target == 0.5);
par = fullfile(inputs,'parameters.json');
upper = fullfile(inputs,'upper_reference_module.json');
groupNames = ["Leg","Brace","Crossbar"];
groups = string(ctx.group_ids);
sc = struct('alpha',0,'scope','declared_physical_ends','axes','ry');
rows = cell(6,1);
b = cell(3,1);
panels = cell(21,1);
for step = 1:2
    mesh = 3-step;
    design = struct('id','X3','max_element_length_m',mesh);
    model = build_tower(par,upper,design);
    model = apply_joint_law(model,sc);
    model.cases = fatigue_unit_cases(model);
    solution = solve_structure(model,"",0);
    ends = fatigue_evaluate(model,solution,ctx,"");
    bound = fatigue_strict_member_bound(ends,ctx);
    pieces = bound.MemberCombined;
    channels = ends.MemberChannels;
    assert(height(pieces)==224 && height(channels)==672);
    for g = 1:3
        q = pieces(string(pieces.Group)==groups(g),:);
        [F,j] = max(q.CombinedRequiredFAT_MPa);
        rows{3*(step-1)+g} = table(mesh,groupNames(g),q.Panel(j),F, ...
            max(q.EndSampledRequiredFAT_MPa),'VariableNames', ...
            {'ElementLimit_m','Group','Panel','Required_MPa','CommonEnd_MPa'});
        if mesh==2
            for p = 1:7
                sub = q(q.Panel==p,:);
                [a,index] = max(sub.CombinedRequiredFAT_MPa);
                panels{7*(g-1)+p} = table(p,groupNames(g),sub.Parent(index),a, ...
                    max(sub.EndSampledRequiredFAT_MPa),'VariableNames', ...
                    {'Panel','Group','ControllingPiece','Required_MPa','CommonEnd_MPa'});
            end
            ch = channels(channels.Parent==q.Parent(j),:);
            k = abs(ch.SignedNormalTransfer_Pa_per_Nm(string(ch.Case)==q.MyDirection(j)));
            t = abs(ch.SignedNormalTransfer_Pa_per_Nm(string(ch.Case)==string(ctx.case_ids(3))));
            [A1,B1] = branch(k*1e-6,F,ctx.spectra.My.normal);
            [A2,B2] = branch(t*1e-6,F,ctx.spectra.Mz.normal);
            A = A1+A2;
            B = B1+B2;
            assert(abs(A/F^3+B/F^5-ctx.damage_target)<1e-10);
            b{g} = table(groupNames(g),q.Panel(j),q.Parent(j),string(q.MyDirection(j)), ...
                A,B,'VariableNames',{'Group','Panel','ControllingPiece', ...
                'BendingChannel','Cubic_MPa3','Quintic_MPa5'});
        end
    end
    if mesh==2
        vals = zeros(224,3);
        names = strings(224,1);
        for j = 1:3
            ch = sortrows(channels(string(channels.Case)==string(ctx.case_ids(j)),:),'Parent');
            assert(isequal(ch.Parent,(1:224)'));
            vals(:,j) = abs(ch.SignedNormalTransfer_Pa_per_Nm);
            names(string(ch.Group)==groups(j)) = groupNames(j);
        end
        coeff = table(ch.Parent,ch.Panel,names,vals(:,1),vals(:,2),vals(:,3), ...
            'VariableNames',{'Piece','Panel','Group','My0_Pa_per_Nm','My45_Pa_per_Nm','Mz_Pa_per_Nm'});
    end
end
mkdir(destination);
writetable(vertcat(rows{:}),fullfile(destination,'mesh_demands.csv'));
writetable(vertcat(panels{:}),fullfile(destination,'panel_demands.csv'));
writetable(vertcat(b{:}),fullfile(destination,'branch_coefficients.csv'));
writetable(coeff,fullfile(destination,'beam_unit_moments.csv'));
end

function [A,B] = branch(k,F,s)
assert(s.m1==3 && s.m2==5);
if k==0
    A=0; B=0;
    return
end
i = 1 + sum(s.ranges(:)<=s.knee_ratio*F/k);
A = k^3*(s.prefix_m1(end)-s.prefix_m1(i))/s.Nref;
B = k^5*s.prefix_m2(i)/(s.Nk*s.knee_ratio^5);
end
