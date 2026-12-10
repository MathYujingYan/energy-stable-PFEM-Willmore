function [Xnew,knew,Vnew,kgnew,Qnew] = ...
    richardson_startup_ZEC(dt,N,Xold,kold,Qold,Uold,lambda)
% Second-order Richardson startup based on the first-order ZEC step.
%
% One full step and two half steps start from the same state.
% X, varkappa, V and Q are extrapolated.
% Geometric kappa is recomputed on the final extrapolated curve.

[Xc,kc,Vc,~,Qc] = ...
    first_order_step_U(dt,N,Xold,kold,Qold,Uold,lambda);

[Xh,kh,Vh,~,Qh] = ...
    first_order_step_U(dt/2,N,Xold,kold,Qold,Uold,lambda);

Uh = (Xh-Xold)/(dt/2);

[Xf,kf,Vf,~,Qf] = ...
    first_order_step_U(dt/2,N,Xh,kh,Qh,Uh,lambda);

Xnew = 2*Xf-Xc;
knew = 2*kf-kc;
Vnew = 2*Vf-Vc;
Qnew = 2*Qf-Qc;

kgnew = compute_geometric_curvature_ZEC(N,Xnew);
end
