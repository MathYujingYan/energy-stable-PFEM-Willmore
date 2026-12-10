function [Y1,Y2,A,bhat,chat] = corrector_linear_parts_ZEC( ...
    dt,N,Xm,km,Vm,kgm,Qm,Xtilde,ktilde,Utilde,lambda)
% Step 2, equations (first four corrector equations).
%
% Confirmed convention:
%   q = Q^{m+1},
%   Q^{m+1/2} = (q+Qm)/2.
%
% The field unknown is
%   Y(q)=[Xx^{m+1};Xy^{m+1};V^{m+1};
%         varkappa^{m+1};kappa^{m+1}]
% and
%   Y(q)=Y1+q*Y2.
%
% Unknown ordering:
% [Xx; Xy; V; varkappa; kappa].

M  = assemble_phj_phi_mass(N,Xtilde);
S  = assemble_dphi_dphi(N,Xtilde);
N1 = assemble_n_phj_phi_mass(N,Xtilde,1);
N2 = assemble_n_phj_phi_mass(N,Xtilde,2);
K2 = assemble_k2_phij_phi(N,Xtilde,ktilde);
B  = assemble_tao_U_dphi_phi(N,Xtilde,Utilde);
BT = B';
gQ = assemble_metric_U_mass(N,Xtilde,Utilde,ktilde);
Z  = sparse(N,N);

% Eq. 1:
% Vmid=(Vnew+Vm)/2, kappamid=(kappanew+kgm)/2,
% varkappamid=(knew+km)/2.
row1 = [Z, Z, 0.5*M, -0.5*S+0.25*K2, -0.5*lambda*M];

% Eq. 2:
% Vmid and varkappamid are CN averages.
row2 = [Z, Z, 0.5*S-0.25*K2, ...
        M/dt-0.25*B+0.25*BT, Z];

% Eq. 3:
% ntilde . (Xnew-Xm)/dt = Vmid.
row3 = [N1/dt, N2/dt, -0.5*M, Z, Z];

% Eq. 4:
% (kappamid ntilde,eta)=-(d_s Xmid,d_s eta).
row4 = [0.5*S, Z, Z, Z, 0.5*N1];
row5 = [Z, 0.5*S, Z, Z, 0.5*N2];

A = [row1;row2;row3;row4;row5];

% Known old-time CN contributions moved to the right-hand side.
b1 = -0.5*M*Vm + 0.5*S*km - 0.25*K2*km ...
     + 0.5*lambda*M*kgm;

b2 = M*km/dt ...
     -0.5*S*Vm + 0.25*K2*Vm ...
     +0.25*(B-BT)*km;

b3 = N1*Xm(:,1)/dt + N2*Xm(:,2)/dt + 0.5*M*Vm;

b4 = -0.5*S*Xm(:,1) - 0.5*N1*kgm;
b5 = -0.5*S*Xm(:,2) - 0.5*N2*kgm;

b = [b1;b2;b3;b4;b5];

% In Eq. 2 the Q term is
% -0.5*Qmid*gQ = -0.25*(q+Qm)*gQ.
% Hence A*Y = bhat + q*chat.
cMid = [zeros(N,1); -0.5*gQ; zeros(3*N,1)];
bhat = b + 0.5*Qm*cMid;
chat = 0.5*cMid;

Y1 = A\bhat;
Y2 = A\chat;
end
