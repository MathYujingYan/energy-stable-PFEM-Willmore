function [Xnew,knew,Vnew,kgnew,Qnew,iterQ] = ...
    first_order_step_ZEC(dt,N,Xm,km,Qm,Uold,lambda)
% ============================================================
% One complete first-order ZEC step, written in the same modular style
% as second_order_step_ZEC.
%
% Input Uold represents d_t X^m.  At m=0 use U^0=V^0 n^0.
% For m>=1 use Uold=(X^m-X^{m-1})/dt.
%
% Internally Xprev=Xm-dt*Uold, so the original algebra is unchanged.
% ============================================================

Xprev=Xm-dt*Uold;

% First four equations: Y(q)=Y1+qY2.
[Y1,Y2]=first_order_linear_parts_ZEC(dt,N,Xm,km,Xprev,lambda);

% Fifth equation: scalar nonlinear solve for q=Q^{m+1}.
F=@(q) first_order_Q_residual_ZEC(q,N,Xm,Xprev,km,Qm,Y1,Y2);
[Qnew,iterQ]=secant_ZEC(F,1,1+0.1*dt,1e-10,100);

% Recover the field variables.
Y=Y1+Qnew*Y2;
[Xnew,knew,Vnew,kgnew]=extract_Y_ZEC(N,Y);
end
