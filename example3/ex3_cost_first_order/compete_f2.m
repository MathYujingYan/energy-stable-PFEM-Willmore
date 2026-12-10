function f=compete_f2(N,X_11,X_12,X1,Xprev,k_11,k_12,k1,q0,q_old)
% Scalar auxiliary equation used by the secant solve.
% Xprev is the actual previous curve for m>=1. At m=0 the caller
% supplies Xprev = X^0-dt*U^0, so that (X^0-Xprev)/dt = U^0 exactly.

a_sum=0;
[h1,tau1]=generate_h1(N,X1,X1);
[~,tau0]=generate_h1(N,X1-Xprev,X1);
v0=dot(tau0,tau1,2);

k2=k_11+q0*k_12;
for j=2:N
    a_sum=a_sum+h1(j)/2*v0(j)*(k2(j)*k1(j)+k2(j-1)*k1(j-1));
end
a_sum=a_sum+h1(1)/2*v0(1)*(k2(1)*k1(1)+k2(N)*k1(N));

b_sum=0;
[~,tau2]=generate_h1(N,X_11+q0*X_12,X1);
[~,tau3]=generate_h1(N,X_11+q0*X_12-X1,X1);
v1=dot(tau2,tau3,2);
for j=2:N
    b_sum=b_sum+h1(j)/2*v1(j)*(k2(j)^2+k2(j-1)^2);
end
b_sum=b_sum+h1(1)/2*v1(1)*(k2(1)^2+k2(N)^2);

f=q0^2-q0*q_old-0.5*a_sum*q0+0.5*b_sum;
end
