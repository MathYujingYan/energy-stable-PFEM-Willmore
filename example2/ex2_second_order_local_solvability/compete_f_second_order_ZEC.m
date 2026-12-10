function f = compete_f_second_order_ZEC( ...
    q,dt,N,Qm,Xm,km,Xtilde,ktilde,Utilde,Y1,Y2,lambda)
% Fifth Step-2 equation.
%
% Confirmed convention:
%   q = Q^{m+1},
%   Qmid = (q+Qm)/2.
%
% Y(q)=Y1+q*Y2 contains the NEW-TIME field variables.

Y = Y1 + q*Y2;
[Xnew,knew,~,~] = extract_Y_ZEC(N,Y);

Qmid = 0.5*(q+Qm);
kmid = 0.5*(knew+km);
Xmid = 0.5*(Xnew+Xm);

% 1) 0.5*Qmid*(d_s Utilde . d_s Xtilde*kti
% lde, kmid)
termA = metric_inner_ZEC(Xtilde,Utilde,ktilde,kmid);

% 2) ((knew-km)/dt,kmid) on predicted curve
Mtilde = assemble_phj_phi_mass(N,Xtilde);
termB = ((knew-km)/dt)'*Mtilde*kmid;

% 3) (D_t^J k, k_J) on predicted curve.
% This is evaluated edgewise using the exact J-chain identity.
[ht,~,~] = edge_geometry_ZEC(Xtilde);
[hn,~,~] = edge_geometry_ZEC(Xnew);
[hm,~,~] = edge_geometry_ZEC(Xm);

Jp = hn./ht;
Jm = hm./ht;

termC = ht(1)/(4*dt) * ...
    (Jp(1)*(knew(1)^2+knew(N)^2) ...
    -Jm(1)*(km(1)^2+km(N)^2));

for j = 2:N
    termC = termC + ht(j)/(4*dt) * ...
        (Jp(j)*(knew(j-1)^2+knew(j)^2) ...
        -Jm(j)*(km(j-1)^2+km(j)^2));
end

% 4) Integral tau_J . d_rho((Xnew-Xm)/dt) d rho
etNew = edge_diff_ZEC(Xnew);
etOld = edge_diff_ZEC(Xm);

den = sqrt(sum(etNew.^2,2)) + sqrt(sum(etOld.^2,2));
if any(den <= 1e-14)
    error('Degenerate edge in tau_J.');
end

tauJ = (etNew+etOld)./den;
termD = sum(sum(tauJ.*((etNew-etOld)/dt),2));

% 5) (d_stilde Xmid,d_stilde((Xnew-Xm)/dt))_Gammatilde
etMid = edge_diff_ZEC(Xmid);
etDt  = (etNew-etOld)/dt;
termE = sum(sum(etMid.*etDt,2)./ht);

lhs = ((q-Qm)/dt)*Qmid;

rhs = 0.5*Qmid*termA ...
      + termB ...
      - termC ...
      - lambda*termD ...
      + lambda*termE;

f = lhs-rhs;
end
