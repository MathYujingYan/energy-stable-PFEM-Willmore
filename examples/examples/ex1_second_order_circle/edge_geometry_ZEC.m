function [h,e,tau] = edge_geometry_ZEC(X)
% Periodic edge geometry using the same indexing as the uploaded code:
% edge 1 connects node N -> 1; edge j (j>=2) connects j-1 -> j.
N = size(X,1);
e = zeros(N,2);
e(1,:) = X(1,:) - X(N,:);
for j = 2:N
    e(j,:) = X(j,:) - X(j-1,:);
end
h = sqrt(sum(e.^2,2));
if any(h <= 0)
    error('Degenerate polygon edge detected.');
end
tau = e ./ h;
end
