% ==second_order nonuniform=========================20260928
% test_PC_CN_circle_true_error_space_time_NEW.m
%
% Space-time convergence test for the second-order PC-CN scheme
%
% Exact expanding circle:
%       R(t) = (1+2t)^(1/4)
%
% Inward-normal convention:
%       varkappa(t) = 1/R(t)
%       V(t) = -1/(2*R(t)^3)
%
% Refinement:
%       N_l  = N0*2^l,   dt_l = dt0/2^l
% Hence dt ~ h, and for a second-order scheme:
%       error = O(h^2 + dt^2) = O(h^2).
% ============================================================

clear; clc; format long e

T = 1;  lambda = 0; 
N0 = 32;  dt0 = 0.1;
levels = 5;  
nonuniform = true;
%nonuniform = false;

N_list  = N0 * 2.^(0:levels-1).';
dt_list = dt0 ./ 2.^(0:levels-1).';

errX = zeros(levels,1);  errK = zeros(levels,1);
errKg = zeros(levels,1);
errV_all = zeros(levels,1);
errV_main = zeros(levels,1);
errV_T = zeros(levels,1);  errQ = zeros(levels,1);
cpu=zeros(levels,1); 
cpuStep=zeros(levels,1);

mX_max = zeros(levels,1);  mK_max = zeros(levels,1);
mV_all_max = zeros(levels,1);  mV_main_max = zeros(levels,1);
mQ_max = zeros(levels,1);

avgQ=zeros(levels,1); maxQ=zeros(levels,1);
QiterHistory=cell(levels,1);

for idt = 1:levels
    N  = N_list(idt);
    dt = dt_list(idt);
    M  = round(T/dt);
    if abs(M*dt - T) > 1e-12
        error('T must be an integer multiple of dt.');
    end

    H = run_PC_CN_circle_complete(T,N,dt,lambda,nonuniform);
    
    cpu(idt)=H.CPU_total; 
    cpuStep(idt)=H.CPU_step;

    validQ = H.QIter(~isnan(H.QIter));

QiterHistory{idt} = H.QIter;

avgQ(idt) = mean(validQ);

maxQ(idt) = max(validQ);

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
        kg= H.kg{m+1};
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

%%

dt_ref = dt_list;

figure; clf; hold on;

loglog(dt_ref, errX, 'v--', 'LineWidth',2.5, 'MarkerSize',7);
loglog(dt_ref, errK, 's-', 'LineWidth',2.5, 'MarkerSize',7);
loglog(dt_ref, errV_all, 'o-.', 'LineWidth',2.5, 'MarkerSize',7);
loglog(dt_ref, errKg, 'd-', 'LineWidth',2.5, 'MarkerSize',7);
loglog(dt_ref, errQ, '*:', 'LineWidth',2.5, 'MarkerSize',8);

dtref2 = [dt_ref(3), dt_ref(2)];
Cref = 30*errX(2)/dt_ref(2)^2;
yref2 = Cref*dtref2.^2;
loglog(dtref2, yref2, 'k-', 'LineWidth',2.5);
text(dtref2(1)*1.2, 3.5*yref2(1), '$\mathbf{O(\Delta t^2)}$', 'Interpreter','latex', 'FontSize',16,'FontWeight','bold');

grid on; box on;
ax = gca;
set(ax, 'XScale','log', 'YScale','log', 'FontSize',13, 'FontWeight','bold', 'LineWidth',1.5);

xticks(sort(dt_ref));
xticklabels(compose('%.5g',sort(dt_ref)));

xlabel('$\Delta t$', 'Interpreter','latex', 'FontSize',17, 'FontWeight','bold');
ylabel('Error', 'Interpreter','latex', 'FontSize',17, 'FontWeight','bold');

xlim([0.8*min(dt_ref),1.15*max(dt_ref)]);

lgd = legend('$\|\mathbf X^h-\mathbf x\|_\infty$', '$\|\kappa_{\rm var}^h-\kappa_{\rm var}\|_\infty$', '$\|V^h-V\|_\infty$', '$\|\kappa^h-\kappa\|_\infty$', '$|Q^h-Q|_\infty$', '$O(\Delta t^2)$', 'Interpreter','latex', 'Location','northwest');
set(lgd, 'FontSize',13, 'FontWeight','bold', 'Box','on');

hold off;


% h_ref = 1./N_list;
% 
% figure; hold on;
% loglog(h_ref, errX, 'v--', 'LineWidth',2.5, 'MarkerSize',8);
% loglog(h_ref, errK, 's-', 'LineWidth',2.5, 'MarkerSize',8);
% loglog(h_ref, errV_all, 'o-.', 'LineWidth',2.5, 'MarkerSize',8);
% loglog(h_ref, errKg, 'd-', 'LineWidth',2.5, 'MarkerSize',8);
% loglog(h_ref, errQ, '*:', 'LineWidth',2.5, 'MarkerSize',9);
% href2 = [0.0025, 0.005];
% Cref = 20;
% yref2 = Cref*href2.^2;
% loglog(href2, yref2, 'k-', 'LineWidth',2);
% text(   0.0030,  2.9*Cref*(0.0026)^2, ...
%     '$O(h^2)$',  'Interpreter','latex', ...
%     'FontSize',14);
% 
% grid on; box on;
% set(gca, 'XScale','log', 'YScale','log', 'FontSize',12);
% xlabel('$h$', 'Interpreter','latex', 'FontSize',14);
% ylabel('Error', 'Interpreter','latex', 'FontSize',14);
% legend( ...
%     '$\|\mathbf X^h-\mathbf x\|_\infty$', ...
%     '$\|\kappa_{\rm var}^h-\kappa_{\rm var}\|_\infty$',...
%     '$\|V^h-V\|_\infty$', ...
%     '$\|\kappa^h-\kappa\|_\infty$', ...
%     '$|Q^h-Q|_\infty$', ...
%     '$O(h^2)$', ...
%     'Interpreter','latex', 'Location','northwest');
% hold off;



% =========================================================
% Local function: EOC
% =========================================================
function EOC = local_eoc(e)
n = length(e);  EOC = nan(n,1);
for i = 2:n
    if e(i-1) > 0 && e(i) > 0
        EOC(i) = log(e(i-1)/e(i)) / log(2);
    end
end
end




% % ============================================================
% % test_PC_CN_circle_true_error_space_time_COMPLETE.m
% %
% % Space-time convergence test for the second-order PC-CN scheme.
% %
% % Exact expanding circle, lambda = 0:
% %
% %   R(t) = (1+2t)^(1/4),
% %   varkappa(t) = 1/R(t),
% %   V(t) = -1/(2R(t)^3).
% %
% % Refinement strategy:
% %
% %   N_l  = N0 * 2^l,
% %   dt_l = dt0 / 2^l,
% %
% % i.e.
% %
% %   h_l  ~ h0 / 2^l,
% %   dt_l = dt0 / 2^l.
% %
% % Thus dt ~ h.
% %
% % For a second-order spatial discretization and a second-order
% % temporal discretization,
% %
% %   error = O(h^2 + dt^2) = O(h^2).
% %
% % Therefore the expected EOC is approximately 2.
% % ============================================================
% 
% clear;
% clc;
% format long e
% 
% %% =========================================================
% % Parameters
% %% =========================================================
% 
% T = 1;
% lambda = 0;
% 
% % Initial spatial and temporal resolutions
% N0  = 64;
% dt0 = 0.04;
% 
% % Number of refinement levels
% levels = 5;
% 
% % Uniform nodes
% nonuniform = false;
% 
% %% =========================================================
% % Construct refinement sequence
% %% =========================================================
% 
% N_list  = zeros(levels,1);
% dt_list = zeros(levels,1);
% 
% for lev = 0:levels-1
% 
%     N_list(lev+1)  = N0 * 2^lev;
% 
%     dt_list(lev+1) = dt0 / 2^lev;
% 
% end
% 
% %% =========================================================
% % Display refinement sequence
% %% =========================================================
% 
% fprintf('\n');
% fprintf('========================================================\n');
% fprintf('Space-time refinement sequence\n');
% fprintf('========================================================\n');
% 
% fprintf('%8s %12s %16s\n', ...
%         'level','N','dt');
% 
% for lev = 1:levels
% 
%     fprintf('%8d %12d %16.8e\n', ...
%         lev-1, ...
%         N_list(lev), ...
%         dt_list(lev));
% 
% end
% 
% %% =========================================================
% % Error storage
% %% =========================================================
% 
% errX = zeros(levels,1);
% errK = zeros(levels,1);
% errV = zeros(levels,1);
% errQ = zeros(levels,1);
% 
% %% =========================================================
% % Main refinement loop
% %% =========================================================
% 
% for idt = 1:levels
% 
%     N  = N_list(idt);
%     dt = dt_list(idt);
% 
%     M = round(T/dt);
% 
%     if abs(M*dt-T) > 1e-12
% 
%         error( ...
%         'T must be an integer multiple of dt.');
% 
%     end
% 
%     fprintf('\n');
%     fprintf('====================================================\n');
%     fprintf('Level %d/%d\n',idt,levels);
%     fprintf('N  = %d\n',N);
%     fprintf('dt = %.8e\n',dt);
%     fprintf('M  = %d\n',M);
%     fprintf('====================================================\n');
% 
%     %% -----------------------------------------------------
%     % Run second-order PC-CN scheme
%     %% -----------------------------------------------------
% 
%     H = run_PC_CN_circle_complete( ...
%         T,N,dt,lambda,nonuniform);
% 
%     %% -----------------------------------------------------
%     % Error at every time level
%     %% -----------------------------------------------------
% 
%     eX = zeros(M+1,1);
%     eK = zeros(M+1,1);
%     eV = zeros(M+1,1);
%     eQ = zeros(M+1,1);
% 
%     for m = 0:M
% 
%         t = m*dt;
% 
%         %% Exact radius
% 
%         R = (1+2*t)^(1/4);
% 
%         %% Exact curvature
% 
%         kExact = 1/R;
% 
%         %% Exact normal velocity
% 
%         VExact = -0.5/R^3;
% 
%         %% Numerical solution
% 
%         X = H.X{m+1};
% 
%         k = H.k{m+1};
% 
%         V = H.V{m+1};
% 
%         Q = H.Q(m+1);
% 
%         %% -------------------------------------------------
%         % X error
%         %
%         % max_j min_q |X_j^m-x(q,t_m)|
%         %
%         % For a circle:
%         %
%         % min_q |X_j-R(cos q,sin q)|
%         % =
%         % ||X_j|-R|
%         %% -------------------------------------------------
% 
%         r = sqrt(sum(X.^2,2));
% 
%         eX(m+1) = max(abs(r-R));
% 
%         %% -------------------------------------------------
%         % Curvature error
%         %% -------------------------------------------------
% 
%         eK(m+1) = ...
%             max(abs(k-kExact));
% 
%         %% -------------------------------------------------
%         % Velocity error
%         %% -------------------------------------------------
% 
%         eV(m+1) = ...
%             max(abs(V-VExact));
% 
%         %% -------------------------------------------------
%         % Q error
%         %% -------------------------------------------------
% 
%         eQ(m+1) = ...
%             abs(Q-1);
% 
%     end
% 
%     %% -----------------------------------------------------
%     % Maximum-in-time errors
%     %% -----------------------------------------------------
% 
%     [errX(idt),idxX] = max(eX);
% 
%     [errK(idt),idxK] = max(eK);
% 
%     [errV(idt),idxV] = max(eV);
% 
%     [errQ(idt),idxQ] = max(eQ);
% 
%     %% -----------------------------------------------------
%     % Print where maximum errors occur
%     %% -----------------------------------------------------
% 
%     fprintf('\nMaximum errors:\n');
% 
%     fprintf( ...
%         'X : %.10e at t = %.8e\n', ...
%         errX(idt),(idxX-1)*dt);
% 
%     fprintf( ...
%         'K : %.10e at t = %.8e\n', ...
%         errK(idt),(idxK-1)*dt);
% 
%     fprintf( ...
%         'V : %.10e at t = %.8e\n', ...
%         errV(idt),(idxV-1)*dt);
% 
%     fprintf( ...
%         'Q : %.10e at t = %.8e\n', ...
%         errQ(idt),(idxQ-1)*dt);
% 
% end
% 
% %% =========================================================
% % EOC
% %
% % Since
% %
% %       h_l / h_{l+1} = 2,
% %
% % and
% %
% %       dt_l / dt_{l+1} = 2,
% %
% % use
% %
% %       EOC = log(error_l/error_{l+1}) / log(2).
% %% =========================================================
% 
% EOCX = local_eoc(errX);
% 
% EOCK = local_eoc(errK);
% 
% EOCV = local_eoc(errV);
% 
% EOCQ = local_eoc(errQ);
% 
% %% =========================================================
% % Print results
% %% =========================================================
% 
% fprintf('\n\n');
% fprintf('============================================================\n');
% fprintf('X TRUE ERROR\n');
% fprintf('============================================================\n');
% 
% local_print( ...
%     N_list,dt_list,errX,EOCX);
% 
% 
% fprintf('\n');
% fprintf('============================================================\n');
% fprintf('varkappa TRUE ERROR\n');
% fprintf('============================================================\n');
% 
% local_print( ...
%     N_list,dt_list,errK,EOCK);
% 
% 
% fprintf('\n');
% fprintf('============================================================\n');
% fprintf('V TRUE ERROR\n');
% fprintf('============================================================\n');
% 
% local_print( ...
%     N_list,dt_list,errV,EOCV);
% 
% 
% fprintf('\n');
% fprintf('============================================================\n');
% fprintf('Q ERROR\n');
% fprintf('============================================================\n');
% 
% local_print( ...
%     N_list,dt_list,errQ,EOCQ);
% 
% %% =========================================================
% % Plot X error
% %% =========================================================
% 
% figure;
% 
% loglog( ...
%     1./N_list, ...
%     errX, ...
%     'o-', ...
%     'LineWidth',1.2);
% 
% hold on;
% 
% %% Reference slope 2
% 
% h_ref = 1./N_list;
% 
% ref = ...
%     errX(1) * ...
%     (h_ref/h_ref(1)).^2;
% 
% loglog( ...
%     h_ref, ...
%     ref, ...
%     '--', ...
%     'LineWidth',1.2);
% 
% set(gca,'XDir','reverse');
% 
% grid on;
% 
% xlabel('h');
% 
% ylabel('||X^h-x||_\infty');
% 
% legend( ...
%     'PC-CN error', ...
%     'slope 2', ...
%     'Location','best');
% 
% %% =========================================================
% % Plot curvature error
% %% =========================================================
% 
% figure;
% 
% loglog( ...
%     1./N_list, ...
%     errK, ...
%     'o-', ...
%     'LineWidth',1.2);
% 
% hold on;
% 
% ref = ...
%     errK(1) * ...
%     (h_ref/h_ref(1)).^2;
% 
% loglog( ...
%     h_ref, ...
%     ref, ...
%     '--', ...
%     'LineWidth',1.2);
% 
% set(gca,'XDir','reverse');
% 
% grid on;
% 
% xlabel('h');
% 
% ylabel('||\varkappa^h-\varkappa||_\infty');
% 
% legend( ...
%     'PC-CN error', ...
%     'slope 2', ...
%     'Location','best');
% 
% %% =========================================================
% % Plot velocity error
% %% =========================================================
% 
% figure;
% 
% loglog( ...
%     1./N_list, ...
%     errV, ...
%     'o-', ...
%     'LineWidth',1.2);
% 
% hold on;
% 
% ref = ...
%     errV(1) * ...
%     (h_ref/h_ref(1)).^2;
% 
% loglog( ...
%     h_ref, ...
%     ref, ...
%     '--', ...
%     'LineWidth',1.2);
% 
% set(gca,'XDir','reverse');
% 
% grid on;
% 
% xlabel('h');
% 
% ylabel('||V^h-V||_\infty');
% 
% legend( ...
%     'PC-CN error', ...
%     'slope 2', ...
%     'Location','best');
% 
% %% =========================================================
% % Local functions
% %% =========================================================
% 
% function EOC = local_eoc(e)
% 
% n = length(e);
% 
% EOC = nan(n,1);
% 
% for i = 2:n
% 
%     if e(i-1)>0 && e(i)>0
% 
%         EOC(i) = ...
%             log(e(i-1)/e(i)) ...
%             / log(2);
% 
%     end
% 
% end
% 
% end
% 
% 
% function local_print(N,dt,e,EOC)
% 
% fprintf( ...
%     '%10s %16s %20s %12s\n', ...
%     'N','dt','error','EOC');
% 
% for i = 1:length(dt)
% 
%     fprintf( ...
%         '%10d %16.8e %20.10e %12.6f\n', ...
%         N(i), ...
%         dt(i), ...
%         e(i), ...
%         EOC(i));
% 
% end
% 
% end