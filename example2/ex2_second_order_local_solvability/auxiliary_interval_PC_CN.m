function S = auxiliary_interval_PC_CN(D,nIntervals,edgeTol)
% Theorem 4.7. L_upper encloses |F''| over the WHOLE interval in exact
% arithmetic. Standard double arithmetic is used (not directed rounding).
% Sampling is reported separately and never used to assert the condition.
if nargin<2, nIntervals=128; end
if nargin<3, edgeTol=1e-12; end
[f,fp]=auxiliary_evaluate_PC_CN(1,D);
S=struct('Fone',f,'dFone',fp,'delta',abs(f),'sigma',abs(fp), ...
    'rho',NaN,'left',NaN,'right',NaN,'minEdge',NaN, ...
    'L_sample',NaN,'L_upper',Inf,'condition',Inf, ...
    'nondegenerate',false,'conditionHolds',false);
if ~isfinite(fp) || abs(fp)<=1e-14 || ~isfinite(f), return; end
S.rho=2*S.delta/S.sigma;
S.left=1-S.rho; S.right=1+S.rho;
if ~isfinite(S.rho), return; end
[ellMin,~]=edge_bounds(D,S.left,S.right);
S.minEdge=min(ellMin);
S.nondegenerate=S.minEdge>edgeTol;
if ~S.nondegenerate, return; end
grid=linspace(S.left,S.right,nIntervals+1);
[~,~,fpp]=auxiliary_evaluate_PC_CN(grid,D);
S.L_sample=max(abs(fpp));
bound=0;
for j=1:nIntervals
    lo=grid(j); hi=grid(j+1);
    [emin,emax,dl,dr,el,er]=edge_bounds(D,lo,hi);
    % ell' is monotone because ell''>=0; ell'' extrema follow from ell.
    lpLo=sum(dl.*D.h2,2)./el;
    lpHi=sum(dr.*D.h2,2)./er;
    lppLo=D.gram./emax.^3; lppHi=D.gram./emin.^3;
    qmin=repmat(lo,size(D.C)); nz=D.C>0;
    qmin(nz)=min(hi,max(lo,-D.B(nz)./(2*D.C(nz))));
    poly=@(q) D.A+D.B.*q+D.C.*q.^2+4*D.lambda;
    pLo=poly(qmin); pHi=max(poly(lo),poly(hi));
    dpLo=D.B+2*D.C*lo; dpHi=D.B+2*D.C*hi;
    [t1lo,t1hi]=product_bounds(lppLo,lppHi,pLo,pHi);
    [t2lo,t2hi]=product_bounds(lpLo,lpHi,dpLo,dpHi);
    flow=2*D.a(3)+sum(t1lo+2*t2lo+2*D.C.*emin)/(4*D.dt);
    fhigh=2*D.a(3)+sum(t1hi+2*t2hi+2*D.C.*emax)/(4*D.dt);
    bound=max(bound,max(abs([flow,fhigh])));
end
% Small floating-point cushion; this is not an interval arithmetic proof.
S.L_upper=max(bound,S.L_sample)*(1+1e-12)+1e-12;
S.condition=2*S.delta*S.L_upper/S.sigma^2;
S.conditionHolds=isfinite(S.condition) && S.condition<=0.5;
end

function [emin,emax,dl,dr,el,er]=edge_bounds(D,lo,hi)
% Exact minimizer of each convex squared edge length, clamped to [lo,hi].
b2=sum(D.h2.^2,2);
qstar=repmat(lo,size(b2)); nz=b2>0;
qstar(nz)=min(hi,max(lo,-sum(D.h1(nz,:).*D.h2(nz,:),2)./b2(nz)));
emin=sqrt(sum((D.h1+qstar.*D.h2).^2,2));
dl=D.h1+lo*D.h2; dr=D.h1+hi*D.h2;
el=sqrt(sum(dl.^2,2)); er=sqrt(sum(dr.^2,2));
emax=max(el,er);
end

function [lo,hi]=product_bounds(alo,ahi,blo,bhi)
p=[alo.*blo,alo.*bhi,ahi.*blo,ahi.*bhi];
lo=min(p,[],2); hi=max(p,[],2);
end
