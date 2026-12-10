function [h,dY] = discrete_ds_ZEC(N,Y,Xm)
% Edgewise arclength derivative on the OLD polygon Xm.
% Edge 1: N -> 1; edge j: j-1 -> j.
assert(isequal(size(Y),[N,2]) && isequal(size(Xm),[N,2]));
prev = [N,1:N-1];
h = sqrt(sum((Xm-Xm(prev,:)).^2,2));
if any(h<=0), error('Degenerate old polygon edge.'); end
dY = (Y-Y(prev,:))./h;
end
