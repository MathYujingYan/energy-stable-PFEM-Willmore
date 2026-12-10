function g = assemble_metric_U_mass(N,current_X,U,k)
% Load vector g_i = ( (d_s U . d_s X) k, phi_i )^h_current_X.
[h,e,~] = edge_geometry_ZEC(current_X);
eU = zeros(N,2);
eU(1,:) = U(1,:) - U(N,:);
for j = 2:N
    eU(j,:) = U(j,:) - U(j-1,:);
end
rate = sum(eU.*e,2)./(h.^2);
g = zeros(N,1);
% edge 1: N -> 1
g(1) = g(1) + 0.5*h(1)*rate(1)*k(1);
g(N) = g(N) + 0.5*h(1)*rate(1)*k(N);
for j = 2:N
    g(j-1) = g(j-1) + 0.5*h(j)*rate(j)*k(j-1);
    g(j)   = g(j)   + 0.5*h(j)*rate(j)*k(j);
end
end
