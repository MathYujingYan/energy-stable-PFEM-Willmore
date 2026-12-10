function [q,iterQ] = secant_ZEC(F,q0,q1,tol,max_iter)
% Scalar secant solve. iterQ is the actual number of secant updates.
f0=F(q0); f1=F(q1);
for iter=1:max_iter
    den=f1-f0;
    if abs(den)<1e-10, error('Secant denominator too small.'); end
    qnew=q1-f1*(q1-q0)/den;
    fnew=F(qnew);
    if abs(qnew-q1)<tol || abs(fnew)<tol
          if abs(fnew)>1e-8
        error('Secant stopped with large residual: %.3e',abs(fnew));
          end
          
        q=qnew; 
        iterQ=iter; 
        return;
    end
    q0=q1; f0=f1; q1=qnew; f1=fnew;
end
error('Secant iteration did not converge in %d iterations.',max_iter);
end
