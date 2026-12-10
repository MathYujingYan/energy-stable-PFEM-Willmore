% ============================================================
% Manifold Cauchy convergence test: ellipse / 3-fold curve
% Compares consecutive refinements at final time T.
% M(G1,G2)=2|Omega1 union Omega2|-|Omega1|-|Omega2|.
% For a second-order PC-CN scheme use dt ~ h (N doubles, dt halves).
% ============================================================
clear; clc; format long e
T=0.1; lambda=0; 
shape='ellipse'; 
%shape='3fold'; 

N0=32; dt0=0.025; levels=5;
N_list=N0*2.^(0:levels-1); 
dt_list=dt0./2.^(0:levels-1);
Xfinal=cell(levels,1);
for lev=1:levels
    N=N_list(lev); dt=dt_list(lev);
    fprintf('level %d: shape=%s, N=%d, dt=%.8e\n',lev,shape,N,dt);
    H=run_PC_CN_curve_complete(T,N,dt,lambda,shape,false);
    Xfinal{lev}=H.Xfinal;
end
% Cauchy error E_l = M(Gamma_l,Gamma_{l+1})
err=nan(levels,1); EOC=nan(levels,1);
for lev=1:levels-1
    err(lev)=manifold_distance_ZEC(Xfinal{lev},Xfinal{lev+1});
end
for lev=2:levels-1
    EOC(lev)=log(err(lev-1)/err(lev))/log(2);
end
fprintf('\n%-8s %-10s %-14s %-14s\n','N','dt','M-Cauchy','EOC');
for lev=1:levels-1
    fprintf('%-8d %-10.4e %-14.6e %-14.6f\n',N_list(lev),dt_list(lev),err(lev),EOC(lev));
end
figure;
valid = 1:levels-1;

h = 1./N_list(valid);
loglog(h,err(valid),'o-','LineWidth',2.5,'MarkerSize',8);
hold on;

C = 2*err(1)/h(1)^2;
loglog(h,C*h.^2,'k--','LineWidth',2.5);

grid on; box on;

ax = gca;
set(ax,'FontSize',14,'FontWeight','bold','LineWidth',1.5,'XScale','log','YScale','log');

xlabel('$\mathbf{h}$','Interpreter','latex','FontSize',17,'FontWeight','bold');
ylabel('$M(\Gamma_h,\Gamma_{h/2})$','Interpreter','latex','FontSize',18,'FontWeight','bold');

lgd = legend('second-order manifold Cauchy error','$\mathbf{O(h^2)}$','Interpreter','latex','Location','northwest');
set(lgd,'FontSize',13,'FontWeight','bold','Box','on');

hold off;

% 
% figure; valid=1:levels-1;
% h=1./N_list(valid);
% loglog(h,err(valid),'o-','LineWidth',2.5,'MarkerSize',8); hold on
% C=2*err(1)/h(1)^2; 
% loglog(h,C*h.^2,'k--','LineWidth',1.4);
% grid on; box on; xlabel('$h$','Interpreter','latex'); ylabel('$M(\Gamma_h,\Gamma_{h/2})$','Interpreter','latex');
% legend('second-order manifold Cauchy error','$O(h^2)$','Interpreter','latex','Location','northwest');
