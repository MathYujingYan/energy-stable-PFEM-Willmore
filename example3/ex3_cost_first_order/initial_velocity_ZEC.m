function [U0,V0,nv] = initial_velocity_ZEC(N,X0,k0,lambda)
% Initial vector velocity for the first step.
% The first-order scheme contains (X^m-X^{m-1})/dt. At m=0 no X^{-1}
% is available. We therefore compute V^0 from the discrete velocity
% equation and set U^0=V^0 n^0 (zero tangential startup velocity).

M=assemble_phj_phi_mass(N,X0);
S=assemble_dphi_dphi(N,X0);
K2=assemble_k2_phij_phi(N,X0,k0);
%V0=M\(S*k0-0.5*K2*k0+lambda*M*k0);
V0= -0.5*ones(N,1);
% Edge unit tangents/normals, with the same inward-normal orientation as
% assemble_n_phj_phi_mass for a counter-clockwise curve.
h=zeros(N,1); nedge=zeros(N,2);
d=X0(1,:)-X0(N,:); 
h(1)=norm(d); 
tau=d/h(1);
nedge(1,:)=[-tau(2),tau(1)];
for j=2:N
    d=X0(j,:)-X0(j-1,:);
    h(j)=norm(d); 
    tau=d/h(j);
    nedge(j,:)=[-tau(2),tau(1)];
end

% Length-weighted vertex normals.
nv=zeros(N,2);
nv(1,:)=h(1)*nedge(1,:)+h(2)*nedge(2,:);
for j=2:N-1
    nv(j,:)=h(j)*nedge(j,:)+h(j+1)*nedge(j+1,:);
end
nv(N,:)=h(N)*nedge(N,:)+h(1)*nedge(1,:);
nrm=sqrt(sum(nv.^2,2));
if any(nrm<1e-14), error('Cannot define startup vertex normal.'); end
nv=nv./nrm;
U0=V0.*nv;
end
