function f = first_order_Q_residual_U(q,dt,N,Qm,Xm,km,Uold,Y1,Y2)
% Residual of first-order auxiliary equation (4.5).
Y = Y1 + q*Y2;
[Xnew,knew,~,~] = extract_Y_ZEC(N,Y);

% old metric-rate term: (d_s Uold . d_s Xm * km, knew)_Xm^h
oldTerm = metric_inner_ZEC(Xm,Uold,km,knew);

% new metric-rate term: (d_s Unew . d_s Xnew * knew, knew)_Xm^h
% IMPORTANT: the inner product in (4.5) is on Gamma^m, so derivatives
% are with respect to Gamma^m. Compute edgewise using h(Xm).
Unew = (Xnew-Xm)/dt;
newTerm = metric_inner_reference_ZEC(Xm,Unew,Xnew,knew,knew);

f = ((q-Qm)/dt)*q - 0.5*q*oldTerm + 0.5*newTerm;
end
