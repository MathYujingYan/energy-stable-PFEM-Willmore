% ============================================================
% First-order ZEC expanding-circle convergence test.
%
% The spatial P1 error is second order, while the time discretization is
% first order. Therefore use h -> h/2 and dt -> dt/4 so that
%     O(h^2)+O(dt) = O(h^2).
%
% ============================================================
clear all
clc
format long e

T=1;
num=5;
N=zeros(num,1); 
dt=zeros(num,1);
N(1)=32; dt(1)=0.1;
for i=2:num
    N(i)=N(i-1)*2;
    dt(i)=dt(i-1)/4;
end
%  nonuniform = false;
nonuniform = true;

MX=zeros(num,1);
Mk=zeros(num,1); 
Mv=zeros(num,1); 
Mkk=zeros(num,1); 
MQ=zeros(num,1);

for i=1:num

    [~,~,~,~,MX(i),Mk(i),Mv(i),Mkk(i),MQ(i),~]=first_accuracy_circle_U0(T,N(i),dt(i),nonuniform);
  
end

orderx=nan(num,1); orderk=nan(num,1); orderv=nan(num,1); orderkk=nan(num,1); orderq=nan(num,1);
mv=4;
for i=2:num
    orderx(i)=log(MX(i-1)/MX(i))/log(mv);
    orderk(i)=log(Mk(i-1)/Mk(i))/log(mv);
    orderv(i)=log(Mv(i-1)/Mv(i))/log(mv);
    orderkk(i)=log(Mkk(i-1)/Mkk(i))/log(mv);
    orderq(i)=log(MQ(i-1)/MQ(i))/log(mv);
end


figure; clf; hold on;
loglog(dt,MX,'v--','LineWidth',2.5,'MarkerSize',7); 
loglog(dt,Mk,'s-','LineWidth',2.5,'MarkerSize',7); 
loglog(dt,Mv,'o-.','LineWidth',2.5,'MarkerSize',7); 
loglog(dt,Mkk,'d-','LineWidth',2.5,'MarkerSize',7); 
loglog(dt,MQ,'*:','LineWidth',2.5,'MarkerSize',8);
% 
% dtref = [0.006, 0.015]; Cref = 1.5; yref = Cref*dtref; 
% loglog(dtref,yref,'k-','LineWidth',2.5);
dtref = [dt(3),dt(2)];
Cref = MX(3)/dt(3)*30;
yref = Cref*dtref;

loglog(dtref,yref,'k-','LineWidth',2.5);

text(0.007,2*Cref*0.0078,'$\mathbf{O(\Delta t)}$','Interpreter','latex','FontSize',16,'FontWeight','bold');
grid on; box on; ax = gca; 

set(ax,'XScale','log','YScale','log','FontSize',13,'FontWeight','bold','LineWidth',1.2);
xticks(sort(dt));
xticklabels(compose('%.5g',sort(dt)));
xlabel('$\Delta t$','Interpreter','latex','FontSize',17,'FontWeight','bold'); 
ylabel('Error','Interpreter','latex','FontSize',17,'FontWeight','bold');
xmin = min(dt); xmax = max(dt); 
xlim([0.8*xmin,1.15*xmax]); 

lgd = legend('$\|\mathbf X^h-\mathbf x\|_\infty$','$\|\kappa_{\rm var}^h-\kappa_{\rm var}\|_\infty$','$\|V^h-V\|_\infty$','$\|\kappa^h-\kappa\|_\infty$','$|Q^h-Q|_\infty$','$O(\Delta t)$','Interpreter','latex','Location','northwest');
set(lgd,'FontSize',13,'FontWeight','bold','Box','on'); 
hold off;

% 
% h=1./N;
% figure;clf; hold on;
% loglog(h,MX,'v--','LineWidth',2.5,'MarkerSize',7);
% loglog(h,Mk,'s-','LineWidth',2.5,'MarkerSize',7);
% loglog(h,Mv,'o-.','LineWidth',2.5,'MarkerSize',7);
% loglog(h,Mkk,'d-','LineWidth',2.5,'MarkerSize',7);
% loglog(h,MQ,'*:','LineWidth',2.5,'MarkerSize',8);
% href2 = [0.0025, 0.005];
% Cref = 75;
% yref2 = Cref*href2.^2;
% loglog(href2, yref2, 'k-', 'LineWidth',2);
% text(   0.0030,  4*Cref*(0.0026)^2,   '$O(h^2)$',  'Interpreter','latex',  'FontSize',15);
% 
% % ref=MX(1)*(h/h(1)).^2;
% % loglog(h,ref,'k--','LineWidth',1.3);
% grid on; box on;
% set(gca, 'XScale','log', 'YScale','log', 'FontSize',12);
% xlabel('$h$','Interpreter','latex'); 
% ylabel('Error','Interpreter','latex');
% xmin = min(h);
% xmax = max(h);
% 
% xlim([0.8*xmin,1.15*xmax]);
% legend( ...
%     '$\|\mathbf X^h-\mathbf x\|_\infty$', ...
%     '$\|\kappa_{\rm var}^h-\kappa_{\rm var}\|_\infty$',...
%     '$\|V^h-V\|_\infty$', ...
%     '$\|\kappa^h-\kappa\|_\infty$', ...
%     '$|Q^h-Q|_\infty$', ...
%     '$O(h^2)$', ...
%     'Interpreter','latex', 'Location','northwest');
% hold off;