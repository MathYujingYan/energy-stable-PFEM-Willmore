function d = manifold_distance_ZEC(X1,X2)
% M(Gamma1,Gamma2) = 2|Omega1 union Omega2|-|Omega1|-|Omega2|
% = area of the symmetric difference.
p1 = polyshape(X1(:,1),X1(:,2),'Simplify',true);
p2 = polyshape(X2(:,1),X2(:,2),'Simplify',true);
A1 = area(p1); A2 = area(p2); Au = area(union(p1,p2));
d = max(0,2*Au-A1-A2);
end
