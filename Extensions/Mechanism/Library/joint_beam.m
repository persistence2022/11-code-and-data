function b=joint_beam(e,xi,xj,joint)
                                                                  
                                                                    
                                                                       
                                                                          
                                                                     
                                                                           
base=beam_element(e,xi,xj);
if nargin<4||isempty(joint)
 joint=struct('alpha_i',[Inf Inf Inf],'alpha_j',[Inf Inf Inf],'reference_length_m',base.L);
 if e.release_i_ry,joint.alpha_i(2)=0;end
 if e.release_j_ry,joint.alpha_j(2)=0;end
end
alpha=[reshape(joint.alpha_i,1,3);reshape(joint.alpha_j,1,3)];
assert(all(alpha>=0 & ~isnan(alpha),'all'),'Joint:Alpha','Alpha must be nonnegative, or Inf for exact rigidity.');
Lref=joint.reference_length_m;validateattributes(Lref,{'numeric'},{'scalar','finite','positive'});
rows=[4 5 6;10 11 12];finite=find(isfinite(alpha));n=14+numel(finite);B=[eye(14),zeros(14,numel(finite))];
spring=zeros(n);springRows=zeros(numel(finite),4);
for j=1:numel(finite)
 [en,axisIndex]=ind2sub([2 3],finite(j));row=rows(en,axisIndex);internal=14+j;
 stiffnessReference=e.young_pa*base.I/Lref;
 if axisIndex==1,stiffnessReference=e.shear_pa*base.J/Lref;end
 k=alpha(en,axisIndex)*stiffnessReference;
 B(row,row)=0;B(row,internal)=1;v=zeros(1,n);v(internal)=1;v(row)=-1;
 spring=spring+k*(v'*v);springRows(j,:)=[en axisIndex internal k];
end
Kbeam=B'*base.K*B;K=Kbeam+spring;M=B'*base.M*B;
internal=13:n;Kii=K(internal,internal);[R,flag]=chol((Kii+Kii')/2);
assert(flag==0,'Joint:InternalMechanism','Static condensation contains an unrestrained internal mechanism.');
solveInternal=@(rhs) R\(R'\rhs);
T=[eye(12);-solveInternal(K(internal,1:12))];
loadLift=[zeros(12,14);solveInternal(B(:,internal)')];
Kc=T'*K*T;Kc=(Kc+Kc')/2;
b=struct('Base',base,'BeamMap',B,'K',K,'M',M,'Kbeam',Kbeam,'Kspring',spring,...
 'LoadMatrix',B'*base.LoadMatrix,'Gravity',B'*base.Gravity,'R',base.R,'L',base.L,...
 'A',base.A,'I',base.I,'J',base.J,'Mass',base.Mass,'SpringRows',springRows,'Alpha',alpha,...
 'ReferenceLength_m',Lref,'TransformGlobalToLocal',blkdiag(base.R,base.R,base.R,base.R,eye(n-12)),...
 'StaticTransform',T,'StaticLoadLift',loadLift,'Kcondensed',Kc,...
 'LoadMatrixCondensed',T'*B'*base.LoadMatrix,'GravityCondensed',T'*B'*base.Gravity,...
 'Mguyan',T'*M*T,'DynamicMassScope','Use full retained M for modes; Mguyan is an explicitly approximate diagnostic only');
end
