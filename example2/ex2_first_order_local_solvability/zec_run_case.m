function results = zec_run_case(T,N,dt,lambda,nonuniform,verbose)
% Shared numerical experiment for all three plotting scripts.
% Entry m stores the update at t = m*dt; figures use Q(t) to avoid
% ambiguity between the loop index and the paper's m+1 convention.
if nargin<6, verbose=false; end
validateattributes(T,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(dt,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(N,{'numeric'},{'scalar','integer','>=',3});
M=round(T/dt);
assert(M>=1 && abs(M*dt-T)<1e-12*max(1,T),'T must be an integer multiple of dt.');
rho=(0:N-1)'/N;
theta=2*pi*rho;
if nonuniform
    theta=theta+0.1*sin(2*pi*rho);
end
X0=[cos(theta),sin(theta)]; 
k0=ones(N,1);
[U0,~,~]=initial_velocity_ZEC(N,X0,k0,lambda);

Xprev=X0-dt*U0; Xm=X0; km=k0; Xx=X0(:,1); Xy=X0(:,2); qOld=1;

coeff=nan(M,5); Qhist=nan(M,1); mismatch=nan(M,1); rootResidual=nan(M,1);
Fone=nan(M,1); dFone=nan(M,1); ddFone=nan(M,1); dddFone=nan(M,1);
delta=nan(M,1); sigma=nan(M,1); rho1=nan(M,1);
term1=nan(M,1); term2=nan(M,1); term3=nan(M,1);
condition=nan(M,1); conditionHolds=false(M,1); rootInInterval=false(M,1);
realRoots=cell(M,1);

for m=1:M
    [X_11,k_11]=solve_elasitic_flow_ZEC_1(dt,N,Xm,Xx,Xy,km,Xprev,lambda);
    [X_12,k_12]=solve_elasitic_flow_ZEC_2(dt,N,Xm,km,Xprev,lambda);
    a=quartic_coefficients_ZEC(N,X_11,X_12,Xm,Xprev,k_11,k_12,km,qOld)/dt;
    coeff(m,:)=a;
    Fpoly=@(q) polyval(fliplr(a),q);
    Fnew=@(q) compete_f2_quartic_ZEC(N,X_11,X_12,Xm,Xprev,k_11,k_12,km,q,qOld)/dt;
    probes=linspace(0.5,1.5,31);
    fnew=arrayfun(Fnew,probes); mismatch(m)=max(abs(Fpoly(probes)-fnew));
    if mismatch(m)>1e-9*max(1,max(abs(fnew))), error('Quartic coefficient mismatch at m=%d: %.3e',m,mismatch(m)); end
    
    Q=local_secant(Fpoly,dt,1e-10,100);
    rootResidual(m)=abs(Fnew(Q));
    if ~isfinite(Q) || ~isfinite(rootResidual(m)) || rootResidual(m)>1e-8, error('Large root residual at m=%d',m); end
    Qhist(m)=Q;
    Fone(m)=Fpoly(1); 
    dFone(m)=a(2)+2*a(3)+3*a(4)+4*a(5);
    ddFone(m)=2*a(3)+6*a(4)+12*a(5); 
    dddFone(m)=6*a(4)+24*a(5);
    delta(m)=abs(Fone(m));
    sigma(m)=abs(dFone(m));
    if sigma(m)<=1e-14, error('F''(1) is too small at m=%d',m); end
    % a4 = (1/2) <|Ds X_12|^2, k_12^2> / dt is nonnegative.
    assert(a(5)>=0,'The quartic leading coefficient must be nonnegative.');
    rho1(m)=2*delta(m)/sigma(m);
    term1(m)=4*delta(m)*abs(ddFone(m))/sigma(m)^2;
    term2(m)=8*delta(m)^2*abs(dddFone(m))/sigma(m)^3;
    term3(m)=192*a(5)*delta(m)^3/sigma(m)^4;
    condition(m)=term1(m)+term2(m)+term3(m);
    conditionHolds(m)=condition(m)<=1;

    rootInInterval(m)=abs(Q-1)<=rho1(m)+1e-12;
    if ~conditionHolds(m), warning('Condition (4.44) fails at m=%d: %.6e',m,condition(m)); end
    if ~rootInInterval(m), warning('Computed Q is outside I_m at m=%d',m); end
    rr=roots(fliplr(a));
    rr=real(rr(abs(imag(rr))<1e-8*max(1,abs(rr)))); 
    realRoots{m}=sort(rr);
    if verbose
    fprintf('m=%d t=%.5f Q=%.12g F(Q)=%.2e condition=%.3e rho=%.3e holds=%d inside=%d\n',m,m*dt,Q,rootResidual(m),condition(m),rho1(m),conditionHolds(m),rootInInterval(m));
    end
    Xnew=X_11+Q*X_12; 
    knew=k_11+Q*k_12;
    Xprev=Xm; Xm=Xnew; km=knew; Xx=Xnew(:,1); Xy=Xnew(:,2); qOld=Q;
end

results=struct('T',T,'N',N,'dt',dt,'coefficients',coeff,'Q',Qhist,'polyMismatch',mismatch,'rootResidual',rootResidual,'F_at_one',Fone,'dF_at_one',dFone,'delta',delta,'sigma',sigma,'rhoLocal',rho1,'condition',condition,'conditionHolds',conditionHolds,'rootInInterval',rootInInterval,'realRoots',{realRoots}, ...
    'time',(1:M)'*dt,'ddF_at_one',ddFone,'dddF_at_one',dddFone, ...
    'conditionTerms',[term1,term2,term3]);


fprintf('dt=%g: max residual=%.3e, max mismatch=%.3e, max condition=%.3e, failed=%d, outside=%d\n', ...
    dt,max(rootResidual),max(mismatch),max(condition),sum(~conditionHolds),sum(~rootInInterval));
end
