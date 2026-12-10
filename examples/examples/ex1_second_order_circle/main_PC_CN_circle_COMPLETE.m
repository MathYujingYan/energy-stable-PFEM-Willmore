% Single complete PC-CN circle run
clear; clc; format long e

T=0.10;
N=128;
dt=1e-3;
lambda=0;
nonuniform=false;

H=run_PC_CN_circle_complete(T,N,dt,lambda,nonuniform);

X0=H.X{1};
Xf=H.X{end};

figure;
plot([X0(:,1);X0(1,1)],[X0(:,2);X0(1,2)],'b--','LineWidth',1.0);
hold on
plot([Xf(:,1);Xf(1,1)],[Xf(:,2);Xf(1,2)],'r-','LineWidth',1.2);
axis equal; grid on
xlabel('x'); ylabel('y');
legend('t=0','t=T');

fprintf('Q(T) = %.16e\n',H.Q(end));
fprintf('mean radius(T) = %.16e\n',mean(sqrt(sum(Xf.^2,2))));
fprintf('exact radius(T)= %.16e\n',(1+2*T)^(1/4));
