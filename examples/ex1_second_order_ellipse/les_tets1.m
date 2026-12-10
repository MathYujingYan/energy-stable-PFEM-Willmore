% Second-order energy-corrected PC-CN Willmore flow  20260929
% Curve evolution + energy + mesh ratio
% Second-order startup: Richardson extrapolation for m=0,1
% Main scheme: PC-CN for m>=2

clear all; clc; 
format long e

T=10; 
N=128;
dt=1e-4; 
lambda=0;

%shape='ellipse'; 
% shape='3fold';

store_history=true;
M=round(T/dt);
if abs(M*dt-T)>1e-12, error('T must be an integer multiple of dt.'); end
if M<2, error('At least two time steps are required.'); end

%X0 = generate_tube(N);
X0 = generate_lemniscate_variant(N);

% X0=initial_curve_ZEC(N,shape);
k0=compute_geometric_curvature_ZEC(N,X0);
kg0=k0;
Q0=1;

M0=assemble_phj_phi_mass(N,X0);
S0=assemble_dphi_dphi(N,X0);
K20=assemble_k2_phij_phi(N,X0,k0);
V0=M0\(S0*k0-0.5*K20*k0+lambda*M0*kg0);

U0=initial_velocity_ZEC(N,X0,k0,lambda);

H=struct;
H.Q=zeros(M+1,1);
H.QIter= NaN(M+1,1);
H.Q(1)=Q0;

if store_history
    H.X=cell(M+1,1); 
    H.k=cell(M+1,1);
    H.V=cell(M+1,1); H.kg=cell(M+1,1);
    H.X{1}=X0; H.k{1}=k0; H.V{1}=V0; H.kg{1}=kg0; H.Q(1)=Q0;
end

energy_test=zeros(M+1,1);
R_h=zeros(M+1,1);
energy_test(1)=0.5*Q0^2+compete_energy(N,X0,k0,lambda);
[h0,~,~]=edge_geometry_ZEC(X0); 
R_h(1)=max(h0)/min(h0);

plot_time = [0,0.2,0.4,1,2,3,4,10];

% plot_time=[0,0.2,0.4,1,2,3,4,10]; 
plot_step=round(plot_time/dt);

figure(1); clf; hold on;
x=X0(:,1); 
y=X0(:,2);
plot([x;x(1)],[y;y(1)],'b-','LineWidth',2);
axis equal; 
xlim([-4.5,4.5]);
ylim([-2,2]);
grid on; box on;
xlabel('$x$','Interpreter','latex','FontSize',14);
ylabel('$y$','Interpreter','latex','FontSize',14);

[X1,k1,V1,kg1,Q1]=richardson_startup_ZEC(dt,N,X0,k0,Q0,U0,lambda);
if store_history
    H.X{2}=X1; H.k{2}=k1; H.V{2}=V1; H.kg{2}=kg1; H.Q(2)=Q1;
end
H.Q(2)=Q1;
energy_test(2)=0.5*Q1^2+compete_energy(N,X1,k1,lambda);
[hh,~,~]=edge_geometry_ZEC(X1); R_h(2)=max(hh)/min(hh);
if any(1==plot_step)
    x=X1(:,1); y=X1(:,2);
    plot([x;x(1)],[y;y(1)],'k-','LineWidth',0.8);
end

U1=(X1-X0)/dt;
[X2,k2,V2,kg2,Q2]=richardson_startup_ZEC(dt,N,X1,k1,Q1,U1,lambda);
if store_history
    H.X{3}=X2; H.k{3}=k2; H.V{3}=V2; H.kg{3}=kg2; H.Q(3)=Q2;
end
H.Q(3)=Q2;

energy_test(3)=0.5*Q2^2+compete_energy(N,X2,k2,lambda);
[hh,~,~]=edge_geometry_ZEC(X2); R_h(3)=max(hh)/min(hh);
if any(2==plot_step)
    x=X2(:,1); y=X2(:,2);
    plot([x;x(1)],[y;y(1)],'k-','LineWidth',0.8);
end

Xm2=X0; Xm1=X1; Xm=X2;
km=k2; Vm=V2; 
kgm=kg2; Qm=Q2;

for m=2:M-1
    [Xnew,knew,Vnew,kgnew,Qnew,iterQ]=second_order_step_ZEC(dt,N,Xm2,Xm1,Xm,km,Vm,kgm,Qm,lambda);

    if store_history
        H.X{m+2}=Xnew; 
        H.k{m+2}=knew; H.V{m+2}=Vnew; H.kg{m+2}=kgnew; 
    end
    H.Q(m+2)=Qnew;
    H.QIter(m+2)=iterQ;


    energy_test(m+2)=0.5*Qnew^2+compete_energy(N,Xnew,knew,lambda);
    [hh,~,~]=edge_geometry_ZEC(Xnew); 
    R_h(m+2)=max(hh)/min(hh);

    current_step=m+1;
    if any(current_step==plot_step)
        x=Xnew(:,1); y=Xnew(:,2);
        if current_step==plot_step(end)
            plot([x;x(1)],[y;y(1)],'r-','LineWidth',2.2);
        else
            plot([x;x(1)],[y;y(1)],'k-','LineWidth',2);
        end
    end

    Xm2=Xm1; Xm1=Xm; Xm=Xnew;
    km=knew; Vm=Vnew; kgm=kgnew; Qm=Qnew;

    if mod(m+1,1000)==0
        fprintf('t = %.4f / %.4f, Q = %.12e\n',(m+1)*dt,T,Qm);
    end
end

validQ = H.QIter(~isnan(H.QIter));

H.Xfinal=Xm; H.kfinal=km; H.Vfinal=Vm; H.kgfinal=kgm; H.Qfinal=Qm;
H.N=N; H.dt=dt; H.T=T;
figure(1);
%legend('t=0','t=1','t=2','t=3','t=5','t=10','t=20','t=50','Location','best');

legend('t=0','t=0.2','t=0.4','t=1','t=2','t=3','t=4','t=10','Location','best');
axis equal; grid on; box on; hold off;

tt=(0:M)'*dt;

figure(2); clf;
ax1=axes;
plot(ax1,tt,energy_test,'b-','LineWidth',2.5);
grid(ax1,'on'); box(ax1,'on');
xlabel(ax1,'$t$','Interpreter','latex','FontSize',14);
ylabel(ax1,'$\mathcal{W}^m$','Interpreter','latex','FontSize',14);
xlim(ax1,[0,T]); set(ax1,'FontSize',12);

idx=(tt>=3)&(tt<=5);
Emin=min(energy_test(idx)); Emax=max(energy_test(idx));
dE=Emax-Emin;
if dE<1e-14
    Ecenter=0.5*(Emin+Emax);
    dE=max(abs(Ecenter),1)*1e-4;
    ymin=Ecenter-dE; ymax=Ecenter+dE;
else
    ymin=Emin-0.10*dE; ymax=Emax+0.10*dE;
end

ax2=axes('Position',[0.58 0.60 0.28 0.27]);
plot(ax2,tt(idx),energy_test(idx),'b-','LineWidth',2.3);
grid(ax2,'on'); box(ax2,'on');
xlim(ax2,[3,5]); ylim(ax2,[ymin,ymax]);
set(ax2,'FontSize',10);
xlabel(ax2,'$t$','Interpreter','latex','FontSize',10);

figure(3); clf;
plot(tt,R_h,'b-','LineWidth',2.5); hold on;
yline(1,'r--','LineWidth',2.3);
grid on; box on;
xlabel('$t$','Interpreter','latex','FontSize',14);
ylabel('$R^m$','Interpreter','latex','FontSize',14);
xlim([0,T]); hold off;

% Figure 4: auxiliary variable Q
figure(4); clf;
plot(tt,H.Q,'b-','LineWidth',2.5); hold on;
yline(1,'r--','LineWidth',2.0);
grid on; box on;
xlabel('$t$','Interpreter','latex','FontSize',14);
ylabel('$Q^m$','Interpreter','latex','FontSize',14);
xlim([0,T]);
set(gca,'FontSize',12);
hold off;

% Figure 5: Q iteration number
validQ = ~isnan(H.QIter);
figure(5); clf;
stairs(tt(validQ),H.QIter(validQ),'b-','LineWidth',2);
grid on; box on;
xlabel('$t$','Interpreter','latex','FontSize',14);
ylabel('$N_{\rm iter}^{Q}$','Interpreter','latex','FontSize',14);
xlim([0,T]);
set(gca,'FontSize',12);