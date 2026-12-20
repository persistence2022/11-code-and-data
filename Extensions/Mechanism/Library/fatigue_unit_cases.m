function cases=fatigue_unit_cases(modelOrNode)
                                                                    
                                                                         
if isstruct(modelOrNode),node=modelOrNode.key_nodes.cut;else,node=modelOrNode;end
assert(isscalar(node)&&node>=1&&node==fix(node));
names={'FAT_MY_000','FAT_MY_045','FAT_MZ'};
vectors=[0 0 0 0 1 0;0 0 0 -1/sqrt(2) 1/sqrt(2) 0;0 0 0 0 0 1];
cases=repmat(struct('id','','gravity_m_s2',[0 0 0],'gravity_groups',{{}},'nodal',zeros(0,7)),3,1);
for j=1:3
    cases(j).id=names{j};cases(j).nodal=[node vectors(j,:)];
end
end
