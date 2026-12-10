function M = assemble_tao_U_dphi_phi(N,current_X,U)
% Matrix for (tau . U, d_s phi_j * phi_i)^h on current_X.
% It is the velocity form of the user's assemble_tao_x_dphi_phi.
[~,~,tau] = edge_geometry_ZEC(current_X);
M = sparse(N,N);
M(N,N) = 0.5*( dot(tau(N,:),U(N,:)) - dot(tau(1,:),U(N,:)) );
for j = 1:N-1
    M(j,j) = 0.5*( dot(tau(j,:),U(j,:)) - dot(tau(j+1,:),U(j,:)) );
end
for j = 1:N-1
    M(j+1,j) = -0.5*dot(tau(j+1,:),U(j+1,:));
end
for j = 2:N
    M(j-1,j) = 0.5*dot(tau(j,:),U(j-1,:));
end
M(1,N) = -0.5*dot(tau(1,:),U(1,:));
M(N,1) =  0.5*dot(tau(1,:),U(N,:));
end
