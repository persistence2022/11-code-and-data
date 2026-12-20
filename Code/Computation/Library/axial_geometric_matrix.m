function [g0,g1] = axial_geometric_matrix(L)
                                                         
                                                              
                                                                       
                                                                     
assert(isscalar(L)&&isfinite(L)&&L>0,'Computation:Geometry','Length must be positive.');
g0=zeros(14);g1=g0;
s=(1+[-sqrt(3/5),0,sqrt(3/5)])/2;w=[5/9,8/9,5/9]*L/2;
for q=1:3
    x=s(q);dh=[(-6*x+6*x*x)/L,1-4*x+3*x*x,(6*x-6*x*x)/L,-2*x+3*x*x];
    bv=zeros(1,14);bw=bv;bv([2 6 8 12])=dh;bw([3 5 9 11])=dh.*[1 -1 1 -1];
    v=w(q)*(bv'*bv+bw'*bw);g0=g0+v;g1=g1+x*v;
end
end
