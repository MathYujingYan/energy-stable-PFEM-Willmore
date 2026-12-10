%%
% ============================================================
% Temporal convergence plot for second-order PC--CN ZEC scheme
% Fixed N, dt -> dt/2
% Reference line: O(dt^2)
% ============================================================

clear; clc; format long e

T = 1;  lambda = 0;  N0 = 64;  dt0 = 0.04;
levels = 5;  
%nonuniform = false;
nonuniform = true;

N_list  = N0 * 2.^(0:levels-1).';
dt_list = dt0 ./ 2.^(0:levels-1).';

errX = zeros(levels,1);  errK = zeros(levels,1);
errKg = zeros(levels,1);
errV_all = zeros(levels,1);
errV_main = zeros(levels,1);
errV_T = zeros(levels,1);  errQ = zeros(levels,1);

mX_max = zeros(levels,1);  mK_max = zeros(levels,1);
mV_all_max = zeros(levels,1);  mV_main_max = zeros(levels,1);
mQ_max = zeros(levels,1);

for idt = 1:levels
  %  N  = N_list(idt);
   N  = 1024*3;
    dt = dt_list(idt);
    M  = round(T/dt);
    if abs(M*dt - T) > 1e-12
        error('T must be an integer multiple of dt.');
    end

    H = run_PC_CN_circle_complete(T,N,dt,lambda,nonuniform);

    % Exact initial velocity for this exact-solution test: R(0)=1 => V(0)=-1/2
    H.V{1} = -0.5*ones(N,1);

    eX = zeros(M+1,1);  eK = zeros(M+1,1);  ekg = zeros(M+1,1);
    eV = zeros(M+1,1);  eQ = zeros(M+1,1);

    for m = 0:M
        t = m*dt;  R = (1+2*t)^(1/4);
        kExact =  1/R;
        kgExact =  1/R;
        VExact = -0.5/R^3;

        X = H.X{m+1};  k = H.k{m+1};
        V = H.V{m+1};  Q = H.Q(m+1);
        kg= H.kg{m+1}
        r = sqrt(sum(X.^2,2));

        eX(m+1) = max(abs(r - R));
        eK(m+1) = max(abs(k - kExact));
        ekg(m+1) = max(abs(kg - kgExact));
        eV(m+1) = max(abs(V - VExact));
        eQ(m+1) = abs(Q - 1);
    end

    [errX(idt),idx] = max(eX);   mX_max(idt) = idx-1;
    [errK(idt),idx] = max(eK);   mK_max(idt) = idx-1;
    [errKg(idt),idx] = max(ekg);
    % V error: m = 0,...,M
    [errV_all(idt),idx] = max(eV);   mV_all_max(idt) = idx-1;

    % V error: main PC-CN stage, m = 2,...,M  (eV(3) <=> m=2)
    [errV_main(idt),idxLocal] = max(eV(3:end));
    mV_main_max(idt) = idxLocal + 1;
    errV_T(idt) = eV(end);

    [errQ(idt),idx] = max(eQ);   mQ_max(idt) = idx-1;
end

EOCX      = local_eoc(errX);
EOCK      = local_eoc(errK);
EOCKg      = local_eoc(errKg);
EOCV_all  = local_eoc(errV_all);
EOCV_main = local_eoc(errV_main);
EOCV_T    = local_eoc(errV_T);
EOCQ      = local_eoc(errQ);

figure;
clf;
hold on;

loglog(dt_list,errX,'v--','LineWidth',2.5,'MarkerSize',8);
loglog(dt_list,errK,'s-','LineWidth',2.5,'MarkerSize',8);
loglog(dt_list,errV_all,'o-.','LineWidth',2.5,'MarkerSize',8);
loglog(dt_list,errKg,'d-','LineWidth',2.5,'MarkerSize',8);
loglog(dt_list,errQ,'*:','LineWidth',2.5,'MarkerSize',9);

dtref = [0.007,0.015];
Cref = 13;
yref2 = Cref*dtref.^2;
loglog(dtref,yref2,'k-','LineWidth',2.5);
text(0.007,2.5*Cref*(0.007)^2,'$\mathbf{O(\Delta t^2)}$','Interpreter','latex','FontSize',16,'FontWeight','bold');

grid on;
box on;

ax = gca;
set(ax,'XScale','log','YScale','log','FontSize',13,'FontWeight','bold','LineWidth',1.3);

xticks(sort(dt_list));
xticklabels({'0.0025','0.005','0.01','0.02','0.04'});

xlabel('${\Delta t}$','Interpreter','latex','FontSize',18,'FontWeight','bold');
ylabel('Error','Interpreter','latex','FontSize',18,'FontWeight','bold');

xmin = min(dt_list);
xmax = max(dt_list);
xlim([0.8*xmin,1.15*xmax]);

ax.XMinorTick = 'on';
ax.YMinorTick = 'on';

lgd = legend('$\|\mathbf X^h-\mathbf x\|_\infty$','$\|\kappa_{\rm var}^h-\kappa_{\rm var}\|_\infty$','$\|V^h-V\|_\infty$','$\|\kappa^h-\kappa\|_\infty$','$|Q^h-Q|_\infty$','$O(\Delta t^2)$','Interpreter','latex','Location','northwest');
set(lgd,'FontSize',13,'FontWeight','bold','Box','on');

hold off;