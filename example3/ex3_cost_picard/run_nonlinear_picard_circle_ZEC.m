function H = run_nonlinear_picard_circle_ZEC(T,N,dt,lambda,nonuniform,tol,max_iter,store_history)
% Complete nonlinear Willmore-flow run using the Picard iteration (4.42).
Mstep = round(T/dt);
if abs(Mstep*dt-T)>1e-12, error('T must be an integer multiple of dt.'); end

rho=(0:N-1)'/N;
if nonuniform
    g=2*pi*rho+0.1*sin(2*pi*rho);
else
    g=2*pi*rho;
end
Y0=[cos(g),sin(g)];

% Paper-style BGN initialization with zero normal velocity.
[X0,k0,deltaX0] = BGN_initialize_ZEC(Y0);
kg0 = compute_geometric_curvature_ZEC(N,X0);
M0=assemble_phj_phi_mass(N,X0);
S0=assemble_dphi_dphi(N,X0);
K20=assemble_k2_phij_phi(N,X0,k0);
% V0=M0\(S0*k0-0.5*K20*k0+lambda*M0*kg0);
V0= -0.5*ones(N,1);

H=struct;
H.PicardIter=nan(Mstep+1,1);
H.PicardResidual=nan(Mstep+1,1);
H.PicardIter(1)=0;
if store_history
    H.X=cell(Mstep+1,1); H.k=cell(Mstep+1,1); H.V=cell(Mstep+1,1); H.kg=cell(Mstep+1,1);
    H.X{1}=X0; H.k{1}=k0; H.V{1}=V0; H.kg{1}=kg0;
end

Xm=X0; km=k0; Vm=V0; kgm=kg0;
CPU_time=0;

for m=0:Mstep-1
     tCPU=tic;
    [Xnew,knew,Vnew,kgnew,it,res] = nonlinear_picard_step_ZEC(dt,N,Xm,km,lambda,tol,max_iter);
     CPU_time=CPU_time+toc(tCPU);

    H.PicardIter(m+2)=it;
    H.PicardResidual(m+2)=res;
    if store_history
        H.X{m+2}=Xnew; H.k{m+2}=knew; H.V{m+2}=Vnew; H.kg{m+2}=kgnew;
    end
    Xm=Xnew; km=knew; Vm=Vnew; kgm=kgnew;
end

H.Xfinal=Xm; H.kfinal=km; H.Vfinal=Vm; H.kgfinal=kgm;
H.CPU=CPU_time; 
H.CPUstep=CPU_time/Mstep;

H.X0=X0; H.k0=k0; H.deltaX0=deltaX0;
H.N=N; H.dt=dt; H.T=T; H.tol=tol; H.lambda=lambda;
end
