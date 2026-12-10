function [Y1,Y2] = first_order_linear_parts_ZEC(dt,N,Xm,km,Xprev,lambda)
% ============================================================
% First-order ZEC linear part.
%
% This combines the former solve_elasitic_flow_ZEC_1 and
% solve_elasitic_flow_ZEC_2 into ONE assembly and ONE two-RHS solve:
%
%       A [Y1,Y2] = [F1,F2].
%
% Hence the common 5N-by-5N matrix A is assembled only once.
% ============================================================

A11=assemble_n_phj_phi_mass(N,Xm,1);
A12=assemble_n_phj_phi_mass(N,Xm,2);
A13=assemble_phj_phi_mass(N,Xm);

A21=assemble_dphi_dphi(N,Xm);
A221=assemble_k2_phij_phi(N,Xm,km);

A2411=assemble_tao_x_dphi_phi(N,Xm,Xprev);
A2422=A2411';

A00=sparse(N,N);

A=[A00, A00, A13,             -A21+0.5*A221,                         -lambda*A13;
   A00, A00, A21-0.5*A221,     A13/dt-0.5*A2411/dt+0.5*A2422/dt,    A00;
   A11/dt, A12/dt, -A13,        A00,                                  A00;
   A21, A00, A00,               A00,                                  A11;
   A00, A21, A00,               A00,                                  A12];

% ------------------------------------------------------------
% RHS corresponding to the former solve_elasitic_flow_ZEC_1.
% ------------------------------------------------------------
F11=zeros(N,1);
F12=A13*km/dt;
F13=A11*Xm(:,1)/dt+A12*Xm(:,2)/dt;
F14=zeros(N,1);
F15=zeros(N,1);
Fbase=[F11;F12;F13;F14;F15];

% ------------------------------------------------------------
% RHS corresponding to the former solve_elasitic_flow_ZEC_2.
% The A_442 term is kept exactly as in the uploaded code.
% ------------------------------------------------------------
A442=assemble_phj_tau1_tau_phi_mass(N,Xm,Xprev);
F21=zeros(N,1);
F22=-0.5*A442*km/dt;
F23=zeros(N,1);
F24=zeros(N,1);
F25=zeros(N,1);
Fcorr=[F21;F22;F23;F24;F25];

% One matrix, two right-hand sides.
YY=A\[Fbase,Fcorr];
Y1=YY(:,1);
Y2=YY(:,2);
end
