function H = run_first_order_circle_ZEC(T,N,dt,lambda,nonuniform,store_history)
% Complete first-order ZEC run for the expanding circle.
M=round(T/dt);
if abs(M*dt-T)>1e-12, error('T must be an integer multiple of dt.'); end

rho=(0:N-1)'/N;
if nonuniform
    theta=2*pi*rho+0.1*sin(2*pi*rho);
else
    theta=2*pi*rho;
end
X0=[cos(theta),sin(theta)];
k0=ones(N,1);
kg0=k0;
Q0=1;
[U0,V0,~]=initial_velocity_ZEC(N,X0,k0,lambda);

H=struct;

if store_history
    H.X=cell(M+1,1); H.k=cell(M+1,1); H.V=cell(M+1,1);
    H.kg=cell(M+1,1); H.Q=zeros(M+1,1); 
    H.QIter=zeros(M,1);
    H.X{1}=X0; H.k{1}=k0; H.V{1}=V0; H.kg{1}=kg0; H.Q(1)=Q0;
end

Xm=X0; km=k0; Vm=V0; kgm=kg0; Qm=Q0; Uold=U0;
CPU_time=0;

for m=0:M-1
    Xold=Xm;

    tCPU=tic;
    [Xnew,knew,Vnew,kgnew,Qnew,iterQ]= first_order_step_ZEC(dt,N,Xm,km,Qm,Uold,lambda);
    CPU_time=CPU_time+toc(tCPU);
    
    Unew=(Xnew-Xold)/dt;
    
    if store_history
        H.X{m+2}=Xnew; H.k{m+2}=knew; H.V{m+2}=Vnew;
        H.kg{m+2}=kgnew; H.Q(m+2)=Qnew;  H.QIter(m+1)=iterQ;
    end

    Xm=Xnew; km=knew; Vm=Vnew; kgm=kgnew; Qm=Qnew; Uold=Unew;
end

H.Xfinal=Xm;
H.kfinal=km; H.Vfinal=Vm; 
H.kgfinal=kgm; H.Qfinal=Qm;
H.CPU=CPU_time; 
H.CPUstep=CPU_time/M;
H.N=N; H.dt=dt; H.T=T;
end
