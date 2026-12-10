function G = assemble_picard_metric_mass_ZEC(N,Xm,Xiter,dt)
% Diagonal lumped matrix for
% (((Xiter-Xm)_rho . Xiter_rho) |Xm_rho|^{-1}/dt, phi_j phi_i)^h.
% With the reference-parameter factors cancelled edgewise, the edge rate is
% ((dXiter-dXm).dXiter)/(dt*|dXm|^2), and the lumped weight is h_m/2.
[hm,em,~] = edge_geometry_ZEC(Xm);
[~,ei,~]  = edge_geometry_ZEC(Xiter);
dei = ei-em;
rate = sum(dei.*ei,2)./(dt*hm.^2);
w = zeros(N,1);
w(1) = 0.5*(hm(1)*rate(1) + hm(2)*rate(2));
for j=2:N-1
    w(j) = 0.5*(hm(j)*rate(j) + hm(j+1)*rate(j+1));
end
w(N) = 0.5*(hm(N)*rate(N) + hm(1)*rate(1));
G = spdiags(w,0,N,N);
end
