function rr=pccn_locate_roots(D,window,Q)
% Locate sign-changing real roots in a finite plotting window.
% No completeness claim: even-multiplicity or very close roots can be missed.
% Reject degenerate edges/poles through residual and geometry checks.
x=linspace(window(1),window(2),2001);
f=arrayfun(@safe_value,x); rr=Q;
for j=1:numel(x)-1
    if ~all(isfinite(f(j:j+1))), continue; end
    if f(j)==0, rr(end+1)=x(j); end %#ok<AGROW>
    if sign(f(j))*sign(f(j+1))<0
        try
            [q,fq,flag]=fzero(@safe_value,x(j:j+1),optimset('TolX',1e-12,'Display','off'));
            if flag>0 && isfinite(fq) && abs(fq)<1e-8
                rr(end+1)=q; %#ok<AGROW>
            end
        catch err
            if ~strcmp(err.identifier,'PC_CN:DegenerateEdge'), rethrow(err); end
        end
    end
end
if f(end)==0, rr(end+1)=x(end); end
rr=sort(rr(:)); rr=rr([true;diff(rr)>1e-8]);

    function y=safe_value(q)
        e=D.h1+q*D.h2;
        if min(sqrt(sum(e.^2,2)))<=1e-12
            y=NaN;
        else
            y=auxiliary_evaluate_PC_CN(q,D);
        end
    end
end
