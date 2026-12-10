function [F,Fp,Fpp,R,Rp,Rpp] = auxiliary_evaluate_PC_CN(q,D)
% B.6--B.11, for scalar or array q. No polynomial approximation to length.
F=zeros(size(q)); 
Fp=F; Fpp=F; R=F; Rp=F; Rpp=F;
for i=1:numel(q)
    z=q(i); d=D.h1+z*D.h2;
    ell=sqrt(sum(d.^2,2));
    if any(ell<=0), error('PC_CN:DegenerateEdge','Zero edge length.'); end
    ellp=sum(d.*D.h2,2)./ell;
    ellpp=D.gram./ell.^3;
    P=D.A+D.B*z+D.C*z^2+4*D.lambda;
    Pp=D.B+2*D.C*z;
    R(i)=sum(ell.*P)/(4*D.dt);
    Rp(i)=sum(ellp.*P+ell.*Pp)/(4*D.dt);
    Rpp(i)=sum(ellpp.*P+2*ellp.*Pp+2*D.C.*ell)/(4*D.dt);
    F(i)=D.a(1)+D.a(2)*z+D.a(3)*z^2+R(i);
    Fp(i)=D.a(2)+2*D.a(3)*z+Rp(i);
    Fpp(i)=2*D.a(3)+Rpp(i);
end
end
