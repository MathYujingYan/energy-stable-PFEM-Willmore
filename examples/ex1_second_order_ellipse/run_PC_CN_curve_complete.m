function H = run_PC_CN_curve_complete(T,N,dt,lambda,shape,store_history)
% Generic second-order energy-corrected PC-CN run.
% shape = 'ellipse' or '3fold'.
if nargin < 6, store_history = true; end
M = round(T/dt);

if abs(M*dt-T)>1e-12, error('T must be an integer multiple of dt.'); end
if M < 2, error('At least two time steps are required.'); end

X0 = initial_curve_ZEC(N,shape);
k0 = compute_geometric_curvature_ZEC(N,X0);
kg0 = k0; 
Q0 = 1;

M0 = assemble_phj_phi_mass(N,X0); S0 = assemble_dphi_dphi(N,X0);
K20 = assemble_k2_phij_phi(N,X0,k0);
V0 = M0\(S0*k0 - 0.5*K20*k0 + lambda*M0*kg0);
U0 = initial_velocity_ZEC(N,X0,k0,lambda);
if store_history
    H.X=cell(M+1,1); H.k=cell(M+1,1); H.V=cell(M+1,1); H.kg=cell(M+1,1); H.Q=zeros(M+1,1);
    H.X{1}=X0; H.k{1}=k0; H.V{1}=V0; H.kg{1}=kg0; H.Q(1)=Q0;
end
[X1,k1,V1,kg1,Q1] = richardson_startup_ZEC(dt,N,X0,k0,Q0,U0,lambda);
if store_history, H.X{2}=X1; H.k{2}=k1; H.V{2}=V1; H.kg{2}=kg1; H.Q(2)=Q1; end

U1=(X1-X0)/dt;
[X2,k2,V2,kg2,Q2] = richardson_startup_ZEC(dt,N,X1,k1,Q1,U1,lambda);
if store_history, H.X{3}=X2; H.k{3}=k2; H.V{3}=V2; H.kg{3}=kg2; H.Q(3)=Q2; end
Xm2=X0; Xm1=X1; Xm=X2; km=k2; Vm=V2; kgm=kg2; Qm=Q2;
for m=2:M-1
    [Xnew,knew,Vnew,kgnew,Qnew] = second_order_step_ZEC(dt,N,Xm2,Xm1,Xm,km,Vm,kgm,Qm,lambda);
    if store_history
        H.X{m+2}=Xnew; H.k{m+2}=knew; H.V{m+2}=Vnew; H.kg{m+2}=kgnew; H.Q(m+2)=Qnew;
    end
    Xm2=Xm1; Xm1=Xm; Xm=Xnew; km=knew; Vm=Vnew; kgm=kgnew; Qm=Qnew;
end
H.Xfinal=Xm; 
H.kfinal=km; 
H.Vfinal=Vm;
H.kgfinal=kgm; 
H.Qfinal=Qm;
H.N=N; H.dt=dt; H.T=T; H.shape=shape;
end
