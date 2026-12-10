function val = metric_inner_reference_ZEC(Xref,U,Xfactor,kleft,kright)
% ((d_s^{ref} U . d_s^{ref} Xfactor) kleft,kright)^h_{Gamma[Xref]}
N = size(Xref,1);
[h,~,~] = edge_geometry_ZEC(Xref);
eU = edge_diff_ZEC(U);
eX = edge_diff_ZEC(Xfactor);
rate = sum(eU.*eX,2)./(h.^2);
val = 0;
val = val + 0.5*h(1)*rate(1)*(kleft(1)*kright(1)+kleft(N)*kright(N));
for j=2:N
    val = val + 0.5*h(j)*rate(j)*(kleft(j-1)*kright(j-1)+kleft(j)*kright(j));
end
end
