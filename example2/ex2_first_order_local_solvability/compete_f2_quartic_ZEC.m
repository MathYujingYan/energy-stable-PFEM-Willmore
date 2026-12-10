function f=compete_f2_quartic_ZEC(N,X_11,X_12,Xm,Xprev,k_11,k_12,km,q,qOld)
% Paper-consistent scalar quartic residual (multiplied by dt).
% IMPORTANT: distinct from the supplied original compete_f2, which
% normalizes each trial vector and is generally NOT a polynomial.
[h,tauM]=discrete_ds_ZEC(N,Xm,Xm);
[~,tauPrev]=discrete_ds_ZEC(N,Xm-Xprev,Xm);
vPrev=sum(tauPrev.*tauM,2);

K=k_11+q*k_12;
[~,T]=discrete_ds_ZEC(N,X_11+q*X_12,Xm);
[~,D]=discrete_ds_ZEC(N,X_11+q*X_12-Xm,Xm);
vNow=sum(T.*D,2);
A=edge_inner_ZEC(h,vPrev,K.*km);
B=edge_inner_ZEC(h,vNow,K.^2);
f=(q.^2-q.*qOld-0.5*q.*A+0.5*B);
end
