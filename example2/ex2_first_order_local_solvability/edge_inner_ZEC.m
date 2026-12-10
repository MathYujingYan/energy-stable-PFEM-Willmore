function val = edge_inner_ZEC(h,v,g)
% Mass-lumped edge quadrature: sum_j h_j*v_j*(g_j+g_{j-1})/2.
N=numel(h); prev=[N,1:N-1];
h=h(:); v=v(:); g=g(:);
assert(numel(v)==N && numel(g)==N);
val=sum(0.5*h.*v.*(g+g(prev)));
end
