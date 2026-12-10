% ============================================================
% First-order ZEC: manifold Cauchy convergence test for ellipse
% E_l=M(Gamma_l(T),Gamma_{l+1}(T)).
% First-order in time + P1 second-order geometry: choose dt~h^2.
% Thus N doubles and dt is divided by 4; expected EOC (vs h) -> 2.
% ============================================================
clear; clc; format long e
T=0.1; lambda=0; shape='ellipse';
N0=32; dt0=0.025; levels=5;
N_list=N0*2.^(0:levels-1);
dt_list=dt0./4.^(0:levels-1);
Xfinal=cell(levels,1);
for lev=1:levels
 N=N_list(lev); 
 dt=dt_list(lev);
 M=round(T/dt);
 if abs(M*dt-T)>1e-12, error('T must be an integer multiple of dt.'); end
 fprintf('level %d: shape=%s, N=%d, dt=%.8e, steps=%d\n',lev,shape,N,dt,M);
 H=run_first_order_curve_U(T,N,dt,lambda,shape,false);
 Xfinal{lev}=H.Xfinal;
end

err=nan(levels,1); EOC=nan(levels,1);
for lev=1:levels-1
 err(lev)=manifold_distance_ZEC(Xfinal{lev},Xfinal{lev+1});
end
for lev=2:levels-1
 EOC(lev)=log(err(lev-1)/err(lev))/log(2);
end

figure;
valid = 1:levels-1;

h = 1./N_list(valid);
loglog(h,err(valid),'o-','LineWidth',2.5,'MarkerSize',8);
hold on;

C = 2*err(1)/h(1)^2;
loglog(h,C*h.^2,'k--','LineWidth',2.5);

grid on;
box on;

ax = gca;
set(ax,'FontSize',14,'FontWeight','bold','LineWidth',1.5,'XScale','log','YScale','log');

xlabel('$\mathbf{h}$','Interpreter','latex','FontSize',17,'FontWeight','bold');
ylabel('$\mathbf{M(\Gamma_h,\Gamma_{h/2})}$','Interpreter','latex','FontSize',17,'FontWeight','bold');

lgd = legend('first-order manifold Cauchy error','$\mathbf{O(h^2)}$','Interpreter','latex','Location','northwest');
set(lgd,'FontSize',13,'FontWeight','bold','Box','on');

hold off;


% figure; valid=1:levels-1; 
% h=1./N_list(valid);
% loglog(h,err(valid),'o-','LineWidth',2.5,'MarkerSize',8); hold on
% C=2*err(1)/h(1)^2;
% loglog(h,C*h.^2,'k--','LineWidth',1.4);
% grid on; box on
% xlabel('$h$','Interpreter','latex');
% ylabel('$M(\Gamma_h,\Gamma_{h/2})$','Interpreter','latex');
% legend('first-order manifold Cauchy error','$O(h^2)$','Interpreter','latex','Location','northwest');
% hold off
