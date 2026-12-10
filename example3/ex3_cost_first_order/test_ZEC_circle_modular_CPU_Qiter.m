% ============================================================
% First-order ZEC Willmore-flow scheme -- modular version
% Expanding-circle true-error / EOC / CPU / Q-iteration test.
%
% Same module style as the second-order code:
%   first_order_step_ZEC
%     -> first_order_linear_parts_ZEC
%     -> scalar Q equation
%     -> extract_Y_ZEC
%
% The former solve_elasitic_flow_ZEC_1 and _2 are combined into one
% assembly and one two-RHS solve A*[Y1,Y2]=[F1,F2].
% ============================================================
clear; clc; format long e

T=1; lambda=0;
N0=32; dt0=0.04; 
levels=5;
nonuniform=true;

N_list=N0*2.^(0:levels-1);
dt_list=dt0./4.^(0:levels-1);

errX=zeros(levels,1); errK=zeros(levels,1); errV=zeros(levels,1);
errKg=zeros(levels,1); errQ=zeros(levels,1);
avgQ=zeros(levels,1); maxQ=zeros(levels,1);
cpu=zeros(levels,1); cpuStep=zeros(levels,1);
QiterHistory=cell(levels,1);

for lev=1:levels
    N=N_list(lev); 
    dt=dt_list(lev);
    M=round(T/dt);

    H=run_first_order_circle_ZEC(T,N,dt,lambda,nonuniform,true);
    cpu(lev)=H.CPU; 
    cpuStep(lev)=H.CPUstep;

    QiterHistory{lev}=H.QIter;
    avgQ(lev)=mean(H.QIter);
    maxQ(lev)=max(H.QIter);

    eX=zeros(M+1,1); eK=zeros(M+1,1); eV=zeros(M+1,1);
    eKg=zeros(M+1,1); eQ=zeros(M+1,1);
    for m=0:M
        t=m*dt; 
        R=(1+2*t)^(1/4);
        kExact=1/R; 
        VExact=-0.5/R^3;

        X=H.X{m+1}; 
        k=H.k{m+1}; V=H.V{m+1};
        kg=H.kg{m+1}; Q=H.Q(m+1);
        r=sqrt(sum(X.^2,2));
        eX(m+1)=max(abs(r-R));
        eK(m+1)=max(abs(k-kExact));
        eV(m+1)=max(abs(V-VExact));
        eKg(m+1)=max(abs(kg-kExact));
        eQ(m+1)=abs(Q-1);
    end
    errX(lev)=max(eX); errK(lev)=max(eK); errV(lev)=max(eV);
    errKg(lev)=max(eKg); errQ(lev)=max(eQ);
end

EOCX=local_eoc(errX); 
EOCK=local_eoc(errK); EOCV=local_eoc(errV);
EOCKg=local_eoc(errKg); EOCQ=local_eoc(errQ);

h=1./N_list; 
% h=dt_list;
figure(1); clf; hold on;
loglog(h,errX,'v--','LineWidth',1.3,'MarkerSize',7);
loglog(h,errK,'s-','LineWidth',1.3,'MarkerSize',7);
loglog(h,errV,'o-.','LineWidth',1.3,'MarkerSize',7);
loglog(h,errKg,'d-','LineWidth',1.3,'MarkerSize',7);
loglog(h,errQ,'*:','LineWidth',1.3,'MarkerSize',8);
ref=errX(1)*(h/h(1)).^2; 
loglog(h,ref,'k--','LineWidth',1.4);

grid on; box on; 
set(gca,'XScale','log','YScale','log','FontSize',12);
xlabel('$h$','Interpreter','latex'); ylabel('Error','Interpreter','latex');
legend('$\|\mathbf X^h-\mathbf x\|_\infty$', ...
    '$\|\kappa_var^h-\kappa_var\|_\infty$', ...
       '$\|V^h-V\|_\infty$', ...
       '$\|\kappa^h-\kappa\|_\infty$',...
       '$|Q^h-Q|_\infty$', '$O(h^2)$', ...
       'Interpreter','latex','Location','northwest');
hold off;


figure(3); clf; 
loglog(N_list,cpu,'o-','LineWidth',1.3,'MarkerSize',7); grid on; box on;
xlabel('$N$','Interpreter','latex','FontSize',14); ylabel('CPU time (s)','Interpreter','latex','FontSize',14);

function EOC=local_eoc(e)
EOC=nan(size(e));
for i=2:length(e)
    if e(i-1)>0 && e(i)>0, EOC(i)=log(e(i-1)/e(i))/log(2); end
end


end
