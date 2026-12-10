function [L,R,h] = curve_length_ratio_ZEC(X)
[h,~,~] = edge_geometry_ZEC(X);
L = sum(h);
R = max(h)/min(h);
end
