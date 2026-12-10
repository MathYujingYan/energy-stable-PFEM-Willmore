function Q=local_secant(f,dt,tol,maxIter)
q0=1; q1=1+0.1*dt; f0=f(q0); f1=f(q1);
if ~isfinite(f0) || ~isfinite(f1), error('Nonfinite initial secant residual.'); end
if abs(f0)<tol, Q=q0; return; end
for k=1:maxIter
    if abs(f1)<tol, Q=q1; return; end
    den=f1-f0;
    if abs(den)<1e-14*max([1,abs(f0),abs(f1)])
        error('Secant denominator too small (iteration %d).',k);
    end
    q2=q1-f1*(q1-q0)/den;
    f2=f(q2);
    if ~isfinite(q2) || ~isfinite(f2), error('Nonfinite secant iterate at iteration %d.',k); end
    if abs(f2)<tol, Q=q2; return; end
    q0=q1; f0=f1; q1=q2; f1=f2;
end
error('Secant did not converge.');
end
