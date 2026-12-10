function H = run_PC_CN_circle_complete(T,N,dt,lambda,nonuniform)
% Complete expanding-circle run for the confirmed PC-CN scheme.
%
% IMPORTANT SIGN CONVENTION OF THESE ASSEMBLY ROUTINES:
% The uploaded assemble_n_phj_phi_mass uses the inward normal for a
% counter-clockwise circle. Hence the unit circle has
%   varkappa(0)=+1,
%   V(0)=-1/2,
% while the radius grows outward.
%
% Therefore the exact quantities used by the companion error test are
%   varkappa(t)=+1/R(t),
%   V(t)=-1/(2R(t)^3).

if abs(lambda)>1e-14
    error('This exact expanding-circle test is implemented for lambda=0.');
end

M = round(T/dt);
if abs(M*dt-T)>1e-12
    error('T must be an integer multiple of dt.');
end
if M < 2
    error('At least two time steps are required for the startup.');
end

rho = (0:N-1)'/N;
if nonuniform
    g = 2*pi*rho + 0.1*sin(2*pi*rho);
else
    g = 2*pi*rho;
end
X0 = [cos(g),sin(g)];

k0= ones(N,1);
kg0 = k0;
Q0 = 1;

% Initial V from the same first equation as the scheme.
% M0 = assemble_phj_phi_mass(N,X0);
% S0 = assemble_dphi_dphi(N,X0);
% K20 = assemble_k2_phij_phi(N,X0,k0);
% V0 = M0\(S0*k0 - 0.5*K20*k0 + lambda*M0*kg0);
V0= -0.5*ones(N,1);

% Initial full vector velocity used only to start the first-order solver.
U0 = initial_velocity_ZEC(N,X0,k0,lambda);

H.X = cell(M+1,1);
H.k = cell(M+1,1);
H.V = cell(M+1,1);
H.kg = cell(M+1,1);
H.Q = zeros(M+1,1);
H.QIter= NaN(M,1);

H.X{1}=X0; H.k{1}=k0; H.V{1}=V0; H.kg{1}=kg0; H.Q(1)=Q0;
CPU_time = 0;

tCPU = tic;
% Richardson startup: t0 -> t1.
[X1,k1,V1,kg1,Q1] = ...
    richardson_startup_ZEC(dt,N,X0,k0,Q0,U0,lambda);
CPU_time = CPU_time + toc(tCPU);

H.X{2}=X1; H.k{2}=k1; H.V{2}=V1; H.kg{2}=kg1; H.Q(2)=Q1;


% Richardson startup: t1 -> t2.
U1 = (X1-X0)/dt;
tCPU = tic;

[X2,k2,V2,kg2,Q2] = ...
    richardson_startup_ZEC(dt,N,X1,k1,Q1,U1,lambda);
CPU_time = CPU_time + toc(tCPU);

H.X{3}=X2; H.k{3}=k2; H.V{3}=V2; H.kg{3}=kg2; H.Q(3)=Q2;

Xm2=X0; Xm1=X1; Xm=X2;
km=k2; Vm=V2; kgm=kg2; Qm=Q2;

for m=2:M-1
     tCPU = tic;
    [Xnew,knew,Vnew,kgnew,Qnew,iterQ] =second_order_step_ZEC( ...
        dt,N,Xm2,Xm1,Xm,km,Vm,kgm,Qm,lambda);
    CPU_time = CPU_time + toc(tCPU);

    H.X{m+2}=Xnew;
    H.k{m+2}=knew;
    H.V{m+2}=Vnew;
    H.kg{m+2}=kgnew;
    H.Q(m+2)=Qnew;
    H.QIter(m+1)=iterQ;

    Xm2=Xm1;
    Xm1=Xm;
    Xm=Xnew;
    km=knew;
    Vm=Vnew;
    kgm=kgnew;
    Qm=Qnew;
end

H.CPU_total = CPU_time;
H.CPU_step  = CPU_time/M;


end
