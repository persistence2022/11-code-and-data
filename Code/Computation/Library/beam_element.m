function b = beam_element(e,xi,xj)
                                                                                
                                                                          
                                                                             
                                                                          
v=xj(:)-xi(:); L=norm(v); assert(L>1e-8,'Fresh:ZeroLength','Zero-length beam.');
ex=v/L;
if isfield(e,'local_y') && numel(e.local_y)==3
    ey=e.local_y(:);
else
    ey=[0;0;1]; if abs(dot(ey,ex))>.9, ey=[0;1;0]; end
end
ey=ey-ex*dot(ey,ex); assert(norm(ey)>1e-10,'Fresh:Axes','Invalid local y.');
ey=ey/norm(ey); ez=cross(ex,ey); R=[ex';ey';ez'];
D=e.outer_diameter_m; t=e.thickness_m;
assert(D>0 && t>0 && 2*t<D,'Fresh:Section','Invalid hollow circle.');
A=pi/4*(D^2-(D-2*t)^2); I=pi/64*(D^4-(D-2*t)^4); J=2*I;
rho=e.density_kg_m3*e.mass_factor; E=e.young_pa; G=e.shear_pa;
rhoGravity=e.density_kg_m3*e.gravity_mass_factor;
ka=zeros(14); kb=zeros(14); kt=zeros(14); m=zeros(14); bg=zeros(14,3);
ss=(1+[-sqrt(3/5),0,sqrt(3/5)])/2; ww=[5/9,8/9,5/9]*L/2;
for j=1:3
    s=ss(j);
    h=[1-3*s^2+2*s^3, L*(s-2*s^2+s^3), 3*s^2-2*s^3, L*(-s^2+s^3)];
    dh=[(-6*s+6*s^2)/L, 1-4*s+3*s^2, (6*s-6*s^2)/L, -2*s+3*s^2];
    ddh=[(-6+12*s)/L^2, (-4+6*s)/L, (6-12*s)/L^2, (-2+6*s)/L];
    nu=zeros(1,14); nv=nu; nw=nu; nt=nu; bu=nu; bv=nu; bw=nu; bt=nu;
    nu([1,13,7,14])=h; bu([1,13,7,14])=dh;
    nv([2,6,8,12])=h; bv([2,6,8,12])=ddh;
    nw([3,5,9,11])=h.*[1,-1,1,-1]; bw([3,5,9,11])=ddh.*[1,-1,1,-1];
    nt([4,10])=[1-s,s]; bt([4,10])=[-1,1]/L;
    ka=ka+ww(j)*E*A*(bu'*bu);
    kb=kb+ww(j)*E*I*(bv'*bv+bw'*bw);
    kt=kt+ww(j)*G*J*(bt'*bt);
    m=m+ww(j)*rho*(A*(nu'*nu+nv'*nv+nw'*nw)+J*(nt'*nt));
    bg=bg+ww(j)*rhoGravity*A*[nu',nv',nw'];
end
b=struct('K',ka+kb+kt,'M',m,'Kaxial',ka,'Kbending',kb,'Ktorsion',kt,...
    'LoadMatrix',bg*R/(rhoGravity*A),'Gravity',bg*R,'R',R,'L',L,'A',A,'I',I,'J',J,'Mass',rho*A*L);
end
