function [Xnew,knew,Vnew,kgnew,Qnew,iterQ,Xtilde,ktilde] = ...
    second_order_step_ZEC(dt,N,Xm2,Xm1,Xm,km,Vm,kgm,Qm,lambda)
% One confirmed second-order PC-CN step, m>=2.
%
% Step 1: first-order predictor over dt/2.
% Step 2: q is directly Q^{m+1}.

Utilde = (2*Xm - 3*Xm1 + Xm2)/dt;

% Predictor old velocity.
Uold = (Xm-Xm1)/dt;
[Xtilde,ktilde,~,~,~] = ...
    predictor_ZEC_half(dt,N,Xm,km,Qm,Uold,lambda);

% First four corrector equations:
% Y(q)=Y1+qY2, q=Q^{m+1}.
[Y1,Y2] = corrector_linear_parts_ZEC( ...
    dt,N,Xm,km,Vm,kgm,Qm,Xtilde,ktilde,Utilde,lambda);

% Fifth equation: solve directly for q=Q^{m+1}.
F = @(qq) compete_f_second_order_ZEC( ...
    qq,dt,N,Qm,Xm,km,Xtilde,ktilde,Utilde,Y1,Y2,lambda);

[q,iterQ] = secant_ZEC(F,1,1+0.1*dt,1e-11,100);
Qnew = q;

Y = Y1 + q*Y2;
[Xnew,knew,Vnew,kgnew] = extract_Y_ZEC(N,Y);
end
