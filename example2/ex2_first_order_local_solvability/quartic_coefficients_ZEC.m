function a=quartic_coefficients_ZEC(N,X_11,X_12,Xm,Xprev,k_11,k_12,km,qOld)
% Ascending coefficients [a0 a1 a2 a3 a4] of compete_f2_quartic_ZEC.
[h,tauM]=discrete_ds_ZEC(N,Xm,Xm);
[~,tauPrev]=discrete_ds_ZEC(N,Xm-Xprev,Xm);
vPrev=sum(tauPrev.*tauM,2);
[~,T1]=discrete_ds_ZEC(N,X_11,Xm);
[~,T2]=discrete_ds_ZEC(N,X_12,Xm);
[~,D1]=discrete_ds_ZEC(N,X_11-Xm,Xm);
b0=sum(T1.*D1,2);
b1=sum(T1.*T2,2)+sum(T2.*D1,2);
b2=sum(T2.*T2,2);
c0=k_11.^2; 
c1=2*k_11.*k_12; 
c2=k_12.^2;

A0=edge_inner_ZEC(h,vPrev,k_11.*km);
A1=edge_inner_ZEC(h,vPrev,k_12.*km);

B0=edge_inner_ZEC(h,b0,c0);
B1=edge_inner_ZEC(h,b0,c1)+edge_inner_ZEC(h,b1,c0);
B2=edge_inner_ZEC(h,b0,c2)+edge_inner_ZEC(h,b1,c1)+edge_inner_ZEC(h,b2,c0);
B3=edge_inner_ZEC(h,b1,c2)+edge_inner_ZEC(h,b2,c1);
B4=edge_inner_ZEC(h,b2,c2);

a=[0.5*B0,-qOld-0.5*A0+0.5*B1,1-0.5*A1+0.5*B2,0.5*B3,0.5*B4];
end
