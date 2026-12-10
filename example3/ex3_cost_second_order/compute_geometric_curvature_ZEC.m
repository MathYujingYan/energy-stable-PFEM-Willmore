function kg = compute_geometric_curvature_ZEC(N,X)
% Least-squares geometric curvature on a fixed polygon X:
% (kg*n,eta)^h = -(d_s X,d_s eta).
N1 = assemble_n_phj_phi_mass(N,X,1);
N2 = assemble_n_phj_phi_mass(N,X,2);
S  = assemble_dphi_dphi(N,X);
A  = [N1; N2];
rhs = [-S*X(:,1); -S*X(:,2)];
kg = A\rhs;
end
