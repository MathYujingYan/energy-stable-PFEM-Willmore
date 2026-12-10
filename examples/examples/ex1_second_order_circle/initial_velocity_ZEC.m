function U0 = initial_velocity_ZEC(N,X0,k0,lambda)
% Zero-tangential startup velocity U0 = V0*n_vertex.
M  = assemble_phj_phi_mass(N,X0);
S  = assemble_dphi_dphi(N,X0);
K2 = assemble_k2_phij_phi(N,X0,k0);
% At t=0 the two curvature variables are initialized consistently by k0.
%V0 = M \ (S*k0 - 0.5*K2*k0 + lambda*M*k0);
V0= -0.5*ones(N,1);
[~,e,tau] = edge_geometry_ZEC(X0);
% Edge normal consistent with assemble_n_phj_phi_mass: (-b,a) for edge (a,b).
nedge = [-tau(:,2), tau(:,1)];
% Length-weighted vertex normal, then normalize.
[h,~,~] = edge_geometry_ZEC(X0);
nv = zeros(N,2);
nv(1,:) = h(1)*nedge(1,:) + h(2)*nedge(2,:);
for j=2:N-1
    nv(j,:) = h(j)*nedge(j,:) + h(j+1)*nedge(j+1,:);
end
nv(N,:) = h(N)*nedge(N,:) + h(1)*nedge(1,:);
nrm = sqrt(sum(nv.^2,2));
if any(nrm < 1e-14), error('Cannot define startup vertex normal.'); end
nv = nv./nrm;
U0 = V0.*nv;
end
