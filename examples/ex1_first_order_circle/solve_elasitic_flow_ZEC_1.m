function [X0,K,V,kk]=solve_elasitic_flow_ZEC_1(dt,N,current_X0,X01,X02,k0,Xprev,lambda)
% First linear subsystem of the first-order ZEC scheme.

A11=assemble_n_phj_phi_mass(N,current_X0,1);
A12=assemble_n_phj_phi_mass(N,current_X0,2);
A13=assemble_phj_phi_mass(N,current_X0);

A_21=assemble_dphi_dphi(N,current_X0);
A_221=assemble_k2_phij_phi(N,current_X0,k0);

A2411=assemble_tao_x_dphi_phi(N,current_X0,Xprev);
A2422=A2411';

A00=zeros(N,N);

A=[A00, A00,      A13,         -A_21+0.5*A_221,             -lambda*A13;
   A00, A00, A_21-0.5*A_221,  A13/dt-0.5*A2411/dt+0.5*A2422/dt,    A00;
   A11/dt, A12/dt,  -A13,  A00, A00;
   A_21, A00,  A00,  A00,  A11;
   A00,  A_21,  A00,  A00,  A12];

F1=zeros(N,1);
F2=A13*k0/dt;
F3=A11*X01/dt+A12*X02/dt;
F4=zeros(N,1);
F5=zeros(N,1);
F=[F1;F2;F3;F4;F5];

X=A\F;

X0(:,1)=X(1:N,1);
X0(:,2)=X(N+1:2*N,1);
V=X(2*N+1:3*N,1);
K=X(3*N+1:4*N,1);
kk=X(4*N+1:end,1);
end
