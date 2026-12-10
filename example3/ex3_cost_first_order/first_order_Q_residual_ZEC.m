function f = first_order_Q_residual_ZEC(q,N,Xm,Xprev,km,Qm,Y1,Y2)
% Scalar auxiliary equation for the first-order ZEC step.
[X_11,k_11,~,~]=extract_Y_ZEC(N,Y1);
[X_12,k_12,~,~]=extract_Y_ZEC(N,Y2);

f=compete_f2(N,X_11,X_12,Xm,Xprev,k_11,k_12,km,q,Qm);
end
