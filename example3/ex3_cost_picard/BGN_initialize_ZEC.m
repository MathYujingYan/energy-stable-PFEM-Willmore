function [X0,k0,deltaX] = BGN_initialize_ZEC(Y0)
% BGN initialization used in the nonlinear scheme experiments.
% Solve for deltaX and k0 from
% (n_Y . deltaX,xi)^h = 0,
% (k0 n_Y,eta)^h = -(d_s(Y0+deltaX),d_s eta).
N = size(Y0,1);
N1 = assemble_n_phj_phi_mass(N,Y0,1);
N2 = assemble_n_phj_phi_mass(N,Y0,2);
S  = assemble_dphi_dphi(N,Y0);
Z  = sparse(N,N);
A = [N1, N2, Z;
     S,  Z,  N1;
     Z,  S,  N2];
rhs = [zeros(N,1); -S*Y0(:,1); -S*Y0(:,2)];
sol = A\rhs;
deltaX = [sol(1:N),sol(N+1:2*N)];
k0 = sol(2*N+1:3*N);
X0 = Y0 + deltaX;
end
