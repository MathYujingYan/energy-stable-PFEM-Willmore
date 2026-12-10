% ============================================================
% Nonlinear Willmore-flow scheme (4.37) solved by Picard iteration (4.42)
% Expanding-circle true-error / EOC test.
%
% Exact circle for lambda=0:
%   R(t)=(1+2t)^(1/4).
%
% User-code sign convention (CCW curve + inward discrete normal):
%   k(t)=+1/R(t),   V(t)=-1/(2R(t)^3).
%
% The nonlinear scheme is first order in time and P1 is second order in
% space. Therefore use N -> 2N and dt -> dt/4, i.e. dt = O(h^2).
%
% Picard stopping tolerance: 1e-10, as in the cited numerical experiment.
% ============================================================
clear; clc; format long e

T=1; lambda=0;
N0=32; dt0=0.04; levels=5;
nonuniform=true;
tol=1e-10; max_iter=100;

N_list=N0*2.^(0:levels-1);
dt_list=dt0./4.^(0:levels-1);

errX=zeros(levels,1); errK=zeros(levels,1); errV=zeros(levels,1); 
errKg=zeros(levels,1);
avgPic=zeros(levels,1); maxPic=zeros(levels,1);
cpu=zeros(levels,1); cpuStep=zeros(levels,1);

for lev=1:levels
    N=N_list(lev); dt=dt_list(lev);
    M=round(T/dt);
    if abs(M*dt-T)>1e-12, error('T must be an integer multiple of dt.'); end
   
    H=run_nonlinear_picard_circle_ZEC(T,N,dt,lambda,nonuniform,tol,max_iter,true);
    
    cpu(lev)=H.CPU; 
    cpuStep(lev)=H.CPUstep;

    eX=zeros(M+1,1); eK=zeros(M+1,1); 
    eV=zeros(M+1,1); eKg=zeros(M+1,1);
    for m=0:M
        t=m*dt; R=(1+2*t)^(1/4);
        kExact=1/R; 
        VExact=-0.5/R^3;

        X=H.X{m+1}; k=H.k{m+1}; V=H.V{m+1}; kg=H.kg{m+1};
        r=sqrt(sum(X.^2,2));
        eX(m+1)=max(abs(r-R));
        eK(m+1)=max(abs(k-kExact));
        eV(m+1)=max(abs(V-VExact));
        eKg(m+1)=max(abs(kg-kExact));
    end
    errX(lev)=max(eX); errK(lev)=max(eK); errV(lev)=max(eV); errKg(lev)=max(eKg);
    its=H.PicardIter(2:end);
    avgPic(lev)=mean(its); maxPic(lev)=max(its);
end

EOCX=local_eoc(errX); EOCK=local_eoc(errK); EOCV=local_eoc(errV); EOCKg=local_eoc(errKg);


h=1./N_list;
figure(1); clf; hold on;
loglog(h,errX,'v--','LineWidth',1.3,'MarkerSize',7);
loglog(h,errK,'s-','LineWidth',1.3,'MarkerSize',7);
loglog(h,errV,'o-.','LineWidth',1.3,'MarkerSize',7);
loglog(h,errKg,'d-','LineWidth',1.3,'MarkerSize',7);
ref=errX(1)*(h/h(1)).^2;
loglog(h,ref,'k--','LineWidth',1.4);
grid on; box on; set(gca,'XScale','log','YScale','log','FontSize',12);
xlabel('$h$','Interpreter','latex'); ylabel('Error','Interpreter','latex');
legend('$\|\mathbf X^h-\mathbf x\|_\infty$', ...
       '$\|\kappa^h-\kappa\|_\infty$', ...
       '$\|V^h-V\|_\infty$', ...
       '$\|\kappa^h-\kappa\|_\infty$', ...
       '$O(h^2)$','Interpreter','latex','Location','northwest');
hold off;

% Picard iteration history on the finest level.
N=N_list(end); dt=dt_list(end); M=round(T/dt);
H=run_nonlinear_picard_circle_ZEC(T,N,dt,lambda,nonuniform,tol,max_iter,false);
tt=(0:M)'*dt;
figure(2); clf;
stairs(tt(2:end),H.PicardIter(2:end),'b-','LineWidth',1.1);
grid on; box on;
xlabel('$t$','Interpreter','latex','FontSize',14);
ylabel('Picard iteration number','Interpreter','latex','FontSize',14);
xlim([0,T]);

function EOC=local_eoc(e)
EOC=nan(size(e));
for i=2:length(e)
    if e(i-1)>0 && e(i)>0
        EOC(i)=log(e(i-1)/e(i))/log(2);
    end
end
end
