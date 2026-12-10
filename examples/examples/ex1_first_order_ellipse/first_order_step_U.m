function [Xnew,knew,Vnew,kgnew,Qnew,iterQ] = first_order_step_U(dt,N,Xm,km,Qm,Uold,lambda)
[Y1,Y2] = first_order_linear_parts_U(dt,N,Xm,km,Uold,lambda);

F = @(q) first_order_Q_residual_U(q,dt,N,Qm,Xm,km,Uold,Y1,Y2);
[Qnew ,iterQ] = secant_ZEC(F,1,1+0.1*dt,1e-10,100);
Y = Y1 + Qnew*Y2;
[Xnew,knew,Vnew,kgnew] = extract_Y_ZEC(N,Y);
end
