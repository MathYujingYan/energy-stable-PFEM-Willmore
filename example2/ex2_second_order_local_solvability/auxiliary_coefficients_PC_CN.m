function D = auxiliary_coefficients_PC_CN(dt,N,Qm,Xm,km,Xt,kt,Ut,Y1,Y2,lambda)
% Appendix B.2--B.6. Coefficients use ascending powers: a0,a1,a2.
assert(isscalar(dt) && isfinite(dt) && dt>0, 'dt must be positive.');
[X1,k1] = extract_Y_ZEC(N,Y1);
[X2,k2] = extract_Y_ZEC(N,Y2);
Mt = assemble_phj_phi_mass(N,Xt);
Mm = assemble_phj_phi_mass(N,Xm);
ht = edge_geometry_ZEC(Xt);
hm = edge_geometry_ZEC(Xm);
h1 = edge_diff_ZEC(X1); 
h2 = edge_diff_ZEC(X2);
em = edge_diff_ZEC(Xm);
H1m = metric_inner_ZEC(Xt,Ut,kt,k1+km);
H2 = metric_inner_ZEC(Xt,Ut,kt,k2);
normDs = @(e) sum(sum(e.^2,2)./ht);
a0 = -Qm^2/(2*dt) - Qm*H1m/8 ...
    -(k1'*Mt*k1-km'*Mt*km)/(2*dt) - km'*Mm*km/(2*dt) ...
    -lambda*sum(hm)/dt - lambda*(normDs(h1)-normDs(em))/(2*dt);
a1 = -(H1m+Qm*H2)/8 - k1'*Mt*k2/dt ...
    -lambda*sum(sum(h1.*h2,2)./ht)/dt;
a2 = 1/(2*dt) - H2/8 - k2'*Mt*k2/(2*dt) ...
    -lambda*normDs(h2)/(2*dt);
prev = [N,1:N-1];
D = struct('dt',dt,'a',[a0,a1,a2],'h1',h1,'h2',h2, ...
    'A',k1(prev).^2+k1.^2, ...
    'B',2*(k1(prev).*k2(prev)+k1.*k2), ...
    'C',k2(prev).^2+k2.^2,'lambda',lambda);
% In 2D this is the Gram determinant in B.8, without subtractive cancellation.
D.gram = (h1(:,1).*h2(:,2)-h1(:,2).*h2(:,1)).^2;
end
