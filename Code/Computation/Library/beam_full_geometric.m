function G=beam_full_geometric(L,Ncoeff,Mycoeff,Mzcoeff,T)
                                                          
                                                                       
                                                                      
                                                                      
                                                             
includeMapping=true;includeDistributedExternalHessian=true;
G=zeros(14);hx=zeros(14,14,2);hy=hx;hz=hx;
for e=1:2
 th=(e-1)*6+(4:6);a=12+e;
 hx(th(2),th(2),e)=-1;hx(th(3),th(3),e)=-1;
 hy(a,th(3),e)=1;hy(th(3),a,e)=1;hy(th(1),th(2),e)=.5;hy(th(2),th(1),e)=.5;
 hz(a,th(2),e)=-1;hz(th(2),a,e)=-1;hz(th(1),th(3),e)=.5;hz(th(3),th(1),e)=.5;
end
if ~includeMapping,hx(:)=0;hy(:)=0;hz(:)=0;end
s=(1+[-sqrt(3/5),0,sqrt(3/5)])/2;w=[5/9,8/9,5/9]*L/2;
for j=1:3
 z=s(j);dh=[(-6*z+6*z*z)/L,1-4*z+3*z*z,(6*z-6*z*z)/L,-2*z+3*z*z];
 ddh=[(-6+12*z)/L^2,(-4+6*z)/L,(6-12*z)/L^2,(-2+6*z)/L];
 bu=zeros(1,14);bv=bu;bw=bu;cu=bu;cv=bu;cw=bu;
 bu([1,13,7,14])=dh;bv([2,6,8,12])=dh;bw([3,5,9,11])=dh.*[1,-1,1,-1];
 cu([1,13,7,14])=ddh;cv([2,6,8,12])=ddh;cw([3,5,9,11])=ddh.*[1,-1,1,-1];
 px=zeros(1,14);py=px;pz=px;dpy=px;dpz=px;
 px([4,10])=[1-z,z];py([5,11])=[1-z,z];pz([6,12])=[1-z,z];
 dpy([5,11])=[-1,1]/L;dpz([6,12])=[-1,1]/L;
 Hax=bu'*bu+bv'*bv+bw'*bw+dh(2)*hx(:,:,1)+dh(4)*hx(:,:,2);
 Hky=symouter(bw,cu)+symouter(px,cv)-ddh(2)*hz(:,:,1)-ddh(4)*hz(:,:,2);
 Hkz=-symouter(bv,cu)+symouter(px,cw)+ddh(2)*hy(:,:,1)+ddh(4)*hy(:,:,2);
 Htor=symouter(bw,dpz)+.5*(symouter(dpy,pz)+symouter(py,dpz));
 N=polyval(fliplr(Ncoeff),z);My=polyval(fliplr(Mycoeff),z);Mz=polyval(fliplr(Mzcoeff),z);
 G=G+w(j)*(N*Hax+My*Hky+Mz*Hkz+T*Htor);
 if includeDistributedExternalHessian
  h=[1-3*z*z+2*z^3,L*(z-2*z*z+z^3),3*z*z-2*z^3,L*(-z*z+z^3)];
  qload=[-Ncoeff(2)/L,2*Mzcoeff(3)/L^2,-2*Mycoeff(3)/L^2];
  G=G-w(j)*(qload(1)*(h(2)*hx(:,:,1)+h(4)*hx(:,:,2))+qload(2)*(h(2)*hy(:,:,1)+h(4)*hy(:,:,2))+qload(3)*(h(2)*hz(:,:,1)+h(4)*hz(:,:,2)));
 end
end
G=(G+G')/2;
end
function v=symouter(a,b),v=a'*b+b'*a;end
