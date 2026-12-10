function [X2,k2,v2,kk,errorx,errork,errorv,errorkk,errorq,Q]=first_accuracy_circle_U0(T,N,dt,nonuniform)
% First-order ZEC scheme: expanding-circle accuracy test.
% lambda=0, exact solution R(t)=(1+2t)^(1/4).
%
% IMPORTANT STARTUP:
% At m=0, do NOT set X^{-1}=X^0. Instead compute U^0=V^0 n^0 from
% the discrete velocity equation. In the unchanged first-order assembly,
% Xprev_start=X^0-dt*U^0 is used only as an algebraic carrier, so that
%       (X^0-Xprev_start)/dt = U^0
% exactly. Thus the first-step formula uses d_t X^0=U^0.

format long
lambda=0;
nums=round(T/dt);
if abs(nums*dt-T)>1e-12, error('T must be an integer multiple of dt.'); end

% Unit circle, counter-clockwise.
rho = (0:N-1)'/N;

if nonuniform
    theta = 2*pi*rho + 0.1*sin(2*pi*rho);
else
    theta = 2*pi*rho;
end

X0 = [cos(theta),sin(theta)];

X01 = X0(:,1);
X02 = X0(:,2);

% Exact initial curvature for the unit circle under the present convention.
k0=ones(N,1);

% Initial velocity d_t X^0 = U^0, instead of X^{-1}=X^0.
[U0,~,~]=initial_velocity_ZEC(N,X0,k0,lambda);
Xprev_start=X0-dt*U0;

X1=X0; k1=k0; X11=X01; X12=X02;
Xprev=Xprev_start;
q_0=1;

error_X=zeros(nums,1); error_k=zeros(nums,1);
error_v=zeros(nums,1); error_kk=zeros(nums,1);
error_Q=zeros(nums,1);



for times=1:nums
    [X_11,k_11,v_11,kk_11]=solve_elasitic_flow_ZEC_1(dt,N,X1,X11,X12,k1,Xprev,lambda);
    [X_12,k_12,v_12,kk_22]=solve_elasitic_flow_ZEC_2(dt,N,X1,k1,Xprev,lambda);

    q0=1; q1=1+0.1*dt; 
    eps1=1e-10; max_iter=100; tol=1e-10;
    fx0=compete_f2(N,X_11,X_12,X1,Xprev,k_11,k_12,k1,q0,q_0);
    fx1=compete_f2(N,X_11,X_12,X1,Xprev,k_11,k_12,k1,q1,q_0);
    converged=false;
    for iter=1:max_iter
        if abs(fx1-fx0)<eps1, error('Secant denominator is too small.'); end
        q_new=q1-fx1*(q1-q0)/(fx1-fx0);
        fx_new=compete_f2(N,X_11,X_12,X1,Xprev,k_11,k_12,k1,q_new,q_0);
        if abs(q_new-q1)<tol || abs(fx_new)<tol
            Q=q_new; 
            converged=true; break;
        end
        q0=q1; q1=q_new; fx0=fx1; fx1=fx_new;
    end
    if ~converged, error('Q did not converge in %d secant iterations.',max_iter); end
    q_0=Q;

    % Exact auxiliary variable for the expanding-circle test: Q(t)=1.
    error_Q(times)=abs(Q-1);

    X2=X_11+Q*X_12;
    v2=v_11+Q*v_12;
    k2=k_11+Q*k_12;
    kk=kk_11+Q*kk_22;

    % Exact expanding circle.
    t=times*dt; R=(1+2*t)^(1/4);
    error_X(times)=max(abs(sqrt(sum(X2.^2,2))-R));
    k_exact=(1+2*t)^(-1/4);
    error_k(times)=max(abs(k2-k_exact));
    error_kk(times)=max(abs(kk-k_exact));
    v_exact=-0.5*(1+2*t)^(-3/4);
    error_v(times)=max(abs(v2-v_exact));

    % Shift time levels. After the first step, Xprev is the true X^{m-1}.
    Xprev=X1;
    X1=X2;
    k1=k2; 
    X11=X2(:,1); 
    X12=X2(:,2);
end

errorx=max(error_X);
errork=max(error_k);
errorv=max(error_v);
errorkk=max(error_kk);
errorq=max(error_Q);
end
