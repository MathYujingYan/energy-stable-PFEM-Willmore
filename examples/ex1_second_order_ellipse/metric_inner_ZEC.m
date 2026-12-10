function val = metric_inner_ZEC(Xref,U,kleft,kright)
% ((d_s U . d_s Xref) kleft, kright)^h_{Gamma[Xref]}
N = size(Xref,1);
[h,e,~] = edge_geometry_ZEC(Xref);
eU = edge_diff_ZEC(U);
rate = sum(eU.*e,2)./(h.^2);
val = 0;
val = val + 0.5*h(1)*rate(1)*(kleft(1)*kright(1)+kleft(N)*kright(N));
for j=2:N
    val = val + 0.5*h(j)*rate(j)*(kleft(j-1)*kright(j-1)+kleft(j)*kright(j));
end
end
