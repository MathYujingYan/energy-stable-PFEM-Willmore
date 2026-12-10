function B = assemble_picard_tangent_matrix_ZEC(N,Xm,Uiter)
% Matrix B such that B*k represents
% (tau^m.Uiter, d_s k * chi)^h on Gamma^m.
[~,~,tau] = edge_geometry_ZEC(Xm);
B = sparse(N,N);
B(N,N) = 0.5*(dot(tau(N,:),Uiter(N,:))-dot(tau(1,:),Uiter(N,:)));
for j=1:N-1
    B(j,j) = 0.5*(dot(tau(j,:),Uiter(j,:))-dot(tau(j+1,:),Uiter(j,:)));
end
for j=1:N-1
    B(j+1,j) = -0.5*dot(tau(j+1,:),Uiter(j+1,:));
end
for j=2:N
    B(j-1,j) = 0.5*dot(tau(j,:),Uiter(j-1,:));
end
B(1,N) = -0.5*dot(tau(1,:),Uiter(1,:));
B(N,1) =  0.5*dot(tau(1,:),Uiter(N,:));
end
