function [Xnew,knew,Vnew,kgnew,iterPic,resPic] = nonlinear_picard_step_ZEC(dt,N,Xm,km,lambda,tol,max_iter)
% Picard-type iteration corresponding to (4.42).
% Unknown ordering: Y=[Xx; Xy; V; k; kg].
M  = assemble_phj_phi_mass(N,Xm);
S  = assemble_dphi_dphi(N,Xm);
N1 = assemble_n_phj_phi_mass(N,Xm,1);
N2 = assemble_n_phj_phi_mass(N,Xm,2);
K2 = assemble_k2_phij_phi(N,Xm,km);
Z  = sparse(N,N);

Xiter = Xm;
kiter = km;
converged = false;

for ell=0:max_iter-1
    Uiter = (Xiter-Xm)/dt;
    B = assemble_picard_tangent_matrix_ZEC(N,Xm,Uiter);
    G = assemble_picard_metric_mass_ZEC(N,Xm,Xiter,dt);

    % (4.42a)-(4.42d), written in the user's block-matrix style.
    A = [Z, Z, M, -S+0.5*K2, -lambda*M;
         Z, Z, S-0.5*K2, M/dt+0.5*G-0.5*B+0.5*B', Z;
         N1/dt, N2/dt, -M, Z, Z;
         S, Z, Z, Z, N1;
         Z, S, Z, Z, N2];

    rhs = [zeros(N,1);
           M*km/dt;
           N1*Xm(:,1)/dt + N2*Xm(:,2)/dt;
           zeros(N,1);
           zeros(N,1)];

    Y = A\rhs;
    Xnext = [Y(1:N),Y(N+1:2*N)];
    Vnext = Y(2*N+1:3*N);
    knext = Y(3*N+1:4*N);
    kgnext = Y(4*N+1:5*N);

    dX = sqrt(sum((Xnext-Xiter).^2,2));
    dk = abs(knext-kiter);
    resPic = max([max(dX),max(dk)]);
    iterPic = ell+1;

    if resPic <= tol
        converged = true;
        break;
    end

    Xiter = Xnext;
    kiter = knext;
end

if ~converged
    error('Picard iteration did not converge in %d iterations. Last residual = %.6e',max_iter,resPic);
end

Xnew = Xnext;
knew = knext;
Vnew = Vnext;
kgnew = kgnext;
end
