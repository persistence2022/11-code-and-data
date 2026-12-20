function out=first_branch_interval(K,H,ritzUpper,width,requirement)
                                                                           
                                                                                   
tic0=tic;n=size(K,1);scale=1./sqrt(full(diag(K)));D=spdiags(scale,0,n,n);A=D*K*D;B=D*H*D;
p=symamd(A);A=A(p,p);B=B(p,p);A=(A+A')/2;B=(B+B')/2;
assert(isfinite(ritzUpper)&&ritzUpper>0);lo=0;hi=ritzUpper*(1+1e-6);count=0;
                                                                             
                                                                             
for k=1:8
 [~,flag]=chol(A-hi*B);count=count+1;if flag>0,break;end;hi=hi*1.02;
end
assert(flag>0,'S2:Bracket','Unable to bracket the first positive critical factor');
minScaledPivot=NaN;
while (hi-lo)/hi>width
 mid=(hi+lo)/2;[R,flag]=chol(A-mid*B);count=count+1;
 if flag==0
  pivot=min(abs(diag(R)));if pivot<1e-8,break;end
  lo=mid;minScaledPivot=pivot;
 else,hi=mid;end
end
decision="UNRESOLVED";if lo>requirement,decision="ACCEPT_NUMERICAL";elseif hi<requirement,decision="REJECT_NUMERICAL";end
out=struct('Lower',lo,'Upper',hi,'RelativeWidth',(hi-lo)/hi,'Factorizations',count,'Decision',decision,...
 'Seconds',toc(tic0),'MinimumAcceptedScaledCholeskyDiagonal',minScaledPivot,'IncludesAllExteriorDOFs',true,...
 'Scope','Floating point full-matrix Cholesky sign bracket; no rigorous directed-rounding certificate');
end
