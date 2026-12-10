function H = run_first_order_curve_U(T,N,dt,lambda,shape,store_history)
% First-order ZEC run with explicit old velocity Uold.
% At m=0: Uold=U0=V0*n0. For m>=1: Uold=(Xm-Xm1)/dt.
if nargin < 6, store_history=false; end
Mstep=round(T/dt);
if abs(Mstep*dt-T)>1e-12, error('T must be an integer multiple of dt.'); end

X0=initial_curve_ZEC(N,shape);
k0=compute_geometric_curvature_ZEC(N,X0);
kg0=k0; Q0=1;

M0=assemble_phj_phi_mass(N,X0); 
S0=assemble_dphi_dphi(N,X0);
K20=assemble_k2_phij_phi(N,X0,k0);
V0=M0\(S0*k0-0.5*K20*k0+lambda*M0*kg0);
Uold=initial_velocity_ZEC(N,X0,k0,lambda);
if store_history
 H.X=cell(Mstep+1,1); 
 H.k=cell(Mstep+1,1);
 H.V=cell(Mstep+1,1); 
 H.kg=cell(Mstep+1,1); 
 H.Q=zeros(Mstep+1,1);
 H.X{1}=X0; H.k{1}=k0; H.V{1}=V0; H.kg{1}=kg0; H.Q(1)=Q0;
end

Xm=X0; km=k0; Qm=Q0; Vm=V0; kgm=kg0;
for m=0:Mstep-1
 [Xnew,knew,Vnew,kgnew,Qnew]=first_order_step_U(dt,N,Xm,km,Qm,Uold,lambda);
 if store_history
  H.X{m+2}=Xnew; H.k{m+2}=knew; H.V{m+2}=Vnew; H.kg{m+2}=kgnew; H.Q(m+2)=Qnew;
 end
 Uold=(Xnew-Xm)/dt;
 Xm=Xnew; 
 km=knew; 
 Vm=Vnew; 
 kgm=kgnew; 
 Qm=Qnew;
end

H.Xfinal=Xm; H.kfinal=km; H.Vfinal=Vm; H.kgfinal=kgm; H.Qfinal=Qm;
H.N=N; H.dt=dt; H.T=T; H.shape=shape;
end
