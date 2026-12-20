function report = check_geometry_input(model)
                                                                          
                                                  
xyz=model.nodes;ele=model.elements;mem=model.members;m=model.metadata;
maxStraight=0;maxLength=0;maxAxis=0;maxSection=0;maxRelease=0;
for p=1:numel(mem)
    parent=mem(p);start=xyz(parent.n1,:);finish=xyz(parent.n2,:);
    tangent=(finish-start)/norm(finish-start);
    ids=find([ele.parent_id]==parent.parent_id);sumLength=0;current=parent.n1;
    for eid=ids
        e=ele(eid);assert(e.n1==current,'FreshCheck:Chain','Broken member subdivision chain.');current=e.n2;
        segment=xyz(e.n2,:)-xyz(e.n1,:);sumLength=sumLength+norm(segment);
        maxStraight=max([maxStraight,norm(cross(xyz(e.n1,:)-start,tangent)),norm(cross(xyz(e.n2,:)-start,tangent))]);
        maxAxis=max([maxAxis,norm(segment/norm(segment)-tangent),abs(dot(tangent,e.local_y)),abs(norm(e.local_y)-1)]);
        if startsWith(parent.group,'lattice_')
            maxSection=max([maxSection,abs(e.outer_diameter_m-parent.bottom_diameter_m),abs(e.thickness_m-parent.thickness_m)]);
        end
        shouldReleaseI=parent.release_i_ry&&eid==ids(1);shouldReleaseJ=parent.release_j_ry&&eid==ids(end);
        maxRelease=max([maxRelease,abs(double(e.release_i_ry)-double(shouldReleaseI)),abs(double(e.release_j_ry)-double(shouldReleaseJ))]);
    end
    assert(current==parent.n2,'FreshCheck:Chain','Member chain does not end at its physical endpoint.');
    maxLength=max(maxLength,abs(sumLength-norm(finish-start)));
end
assert(maxStraight<1e-8&&maxLength<1e-8&&maxAxis<1e-9&&maxSection<1e-12&&maxRelease==0, ...
    'FreshCheck:Member','Geometry, axes, sections or release mapping failed.');
crossingError=0;normalError=0;centreDegreeError=0;
for k=1:numel(m.face_checks)
    face=m.face_checks(k);corners=xyz(face.corner_nodes,:);
    lowerWidth=norm(corners(2,:)-corners(1,:));upperWidth=norm(corners(3,:)-corners(4,:));
    f=lowerWidth/(lowerWidth+upperWidth);
    direct=corners(1,:)+f*(corners(3,:)-corners(1,:));
    crossingError=max(crossingError,norm(direct-xyz(face.centre_node,:)));
    connected=find([mem.n1]==face.centre_node|[mem.n2]==face.centre_node);
    centreDegreeError=max(centreDegreeError,abs(numel(connected)-6));
    assert(all(~[mem(connected).release_i_ry]),'FreshCheck:Joint','A centre rotation is released.');
    for p=connected
        t=(xyz(mem(p).n2,:)-xyz(mem(p).n1,:))/mem(p).physical_length_m;
        ez=cross(t,mem(p).local_y);normalError=max(normalError,norm(ez-face.normal));
    end
end
assert(crossingError<1e-8&&normalError<1e-9&&centreDegreeError==0,'FreshCheck:Crossing','X centre, joint degree or face orientation failed.');
top=xyz(model.key_nodes.lattice_top,:);
topDiameterError=max(abs(2*hypot(top(:,1),top(:,2))-m.top_diameter_m));
topHeightError=max(abs(top(:,3)-m.lattice_height_m));
assert(topDiameterError<1e-9&&topHeightError<1e-9,'FreshCheck:Interface','Top interface changed.');
rawPairs=sort([[ele.n1]',[ele.n2]'],2);
assert(size(unique(rawPairs,'rows'),1)==numel(ele),'FreshCheck:Duplicate','Duplicate FE connectivity.');
report=struct('passed',true,'max_collinearity_error_m',maxStraight,'max_parent_length_error_m',maxLength, ...
    'max_axis_error',maxAxis,'max_lattice_section_error_m',maxSection,'release_mapping_error',maxRelease, ...
    'independent_crossing_error_m',crossingError,'face_local_normal_error',normalError, ...
    'centre_degree_error',centreDegreeError,'top_diameter_error_m',topDiameterError,'top_height_error_m',topHeightError, ...
    'node_count',size(xyz,1),'element_count',numel(ele),'physical_member_count',numel(mem), ...
    'statement','Geometric consistency only; no structural or engineering safety conclusion');
end
