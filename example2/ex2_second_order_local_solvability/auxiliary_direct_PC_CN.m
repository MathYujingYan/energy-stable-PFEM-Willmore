function F = auxiliary_direct_PC_CN(q,dt,N,Qm,Xm,km,Xt,kt,Ut,Y1,Y2,lambda)
% Independent evaluation of B.1 using mass matrices and geometric lengths.
[X,k] = extract_Y_ZEC(N,Y1+q*Y2);
Mt=assemble_phj_phi_mass(N,Xt);
Mn=assemble_phj_phi_mass(N,X);
Mm=assemble_phj_phi_mass(N,Xm);
ht=edge_geometry_ZEC(Xt);
hn=edge_geometry_ZEC(X); 
hm=edge_geometry_ZEC(Xm);
kmid=(k+km)/2;
eMid=edge_diff_ZEC((X+Xm)/2);
eDt=edge_diff_ZEC((X-Xm)/dt);
F=(q^2-Qm^2)/(2*dt) ...
    -(q+Qm)*metric_inner_ZEC(Xt,Ut,kt,kmid)/4 ...
    -(k-km)'*Mt*kmid/dt ...
    +(k'*Mn*k-km'*Mm*km)/(2*dt) ...
    +lambda*(sum(hn)-sum(hm))/dt ...
    -lambda*sum(sum(eMid.*eDt,2)./ht);
end
