function [Y1,Y2,A,b,c] = first_order_linear_parts_U(dt,N,Xm,km,Uold,lambda)
% First-order equations (4.1)-(4.4) with supplied old velocity Uold.
% A*Y(q)=b+q*c, q=Q^{m+1}.
M  = assemble_phj_phi_mass(N,Xm);
S  = assemble_dphi_dphi(N,Xm);
N1 = assemble_n_phj_phi_mass(N,Xm,1);
N2 = assemble_n_phj_phi_mass(N,Xm,2);
K2 = assemble_k2_phij_phi(N,Xm,km);
B  = assemble_tao_U_dphi_phi(N,Xm,Uold);
BT = B';
gQ = assemble_metric_U_mass(N,Xm,Uold,km);
Z  = sparse(N,N);

A = [Z, Z, M, -S+0.5*K2, -lambda*M;
     Z, Z, S-0.5*K2, M/dt-0.5*B+0.5*BT, Z;
     N1/dt, N2/dt, -M, Z, Z;
     S, Z, Z, Z, N1;
     Z, S, Z, Z, N2];

b = [zeros(N,1);
     M*km/dt;
     N1*Xm(:,1)/dt + N2*Xm(:,2)/dt;
     zeros(N,1);
     zeros(N,1)];

c = [zeros(N,1); -0.5*gQ; zeros(3*N,1)];
Y1 = A\b;
Y2 = A\c;
% end
