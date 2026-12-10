function e = edge_diff_ZEC(X)
N = size(X,1);
e = zeros(N,size(X,2));
e(1,:) = X(1,:) - X(N,:);
for j=2:N
    e(j,:) = X(j,:) - X(j-1,:);
end
end
