function selftest_PC_CN_auxiliary()
% Regression checks: non-circular affine fields, nonzero lambda, interval
% degeneration, rho=0, sigma=0, and a short actual PC-CN evolution.
rng(7);
N=24; theta=2*pi*(0:N-1)'/N;
Xm=[1.2*cos(theta),0.8*sin(theta)];
Xt=Xm+0.01*[cos(2*theta),sin(3*theta)];
km=1+0.2*cos(theta); kt=km+0.03*sin(2*theta);
Ut=[0.1*cos(theta),-0.07*sin(2*theta)];
X1=Xm+0.02*[sin(theta),cos(theta)];
X2=0.01*[cos(3*theta),sin(2*theta)];
k1=km+0.04*sin(theta); k2=0.03*cos(2*theta);
Y1=[X1(:,1);X1(:,2);zeros(N,1);k1;zeros(N,1)];
Y2=[X2(:,1);X2(:,2);zeros(N,1);k2;zeros(N,1)];
for lambda=[0,0.3,-0.1]
    D=auxiliary_coefficients_PC_CN(0.02,N,0.99,Xm,km,Xt,kt,Ut,Y1,Y2,lambda);
    direct=@(q) auxiliary_direct_PC_CN(q,0.02,N,0.99,Xm,km,Xt,kt,Ut,Y1,Y2,lambda);
    legacy=@(q) compete_f_second_order_ZEC(q,0.02,N,0.99,Xm,km,Xt,kt,Ut,Y1,Y2,lambda);
    for q=linspace(-0.5,1.5,9)
        [f,df,ddf]=auxiliary_evaluate_PC_CN(q,D);
        assert(abs(f-direct(q))<1e-10 && abs(f-legacy(q))<1e-10);
        h=1e-3;
        values=arrayfun(direct,q+h*(-2:2));
        fd=(values(1)-8*values(2)+8*values(4)-values(5))/(12*h);
        fdd=(-values(5)+16*values(4)-30*values(3)+16*values(2)-values(1))/(12*h^2);
        assert(abs(df-fd)<1e-6*max(1,abs(df)));
        assert(abs(ddf-fdd)<1e-5*max(1,abs(ddf)));
    end
    S=auxiliary_interval_PC_CN(D,64,1e-12);
    assert(S.nondegenerate);
    [~,~,dd]=auxiliary_evaluate_PC_CN(linspace(S.left,S.right,2001),D);
    assert(max(abs(dd))<=S.L_upper*(1+1e-12));
end
% Non-collinear random affine edges exercise signed product bounds.
for j=1:15
    E=D;
    E.h1=randn(N,2); E.h2=0.15*randn(N,2);
    E.gram=(E.h1(:,1).*E.h2(:,2)-E.h1(:,2).*E.h2(:,1)).^2;
    E.a=[-0.2,5,0.3]; E.lambda=0.1*(-1)^j;
    S=auxiliary_interval_PC_CN(E,64,1e-12);
    if S.nondegenerate
        q=S.left+(S.right-S.left)*rand(1,2001);
        [~,~,dd]=auxiliary_evaluate_PC_CN(q,E);
        assert(max(abs(dd))<=S.L_upper*(1+1e-12));
    end
end
% F(q)=q-1, fixed nonzero edge: delta=0, I={1}.
E=struct('dt',1,'a',[-1,1,0],'h1',[1,0],'h2',[0,0], ...
    'A',0,'B',0,'C',0,'lambda',0,'gram',0);
S=auxiliary_interval_PC_CN(E);
assert(S.rho==0 && S.condition==0 && S.conditionHolds);
E.a=[1,0,0]; S=auxiliary_interval_PC_CN(E);
assert(~S.conditionHolds && isnan(S.rho));
% F=q gives I=[-1,3], containing a collapsing edge at q=2.
E.a=[0,1,0]; E.h1=[-2,0]; E.h2=[1,0];
S=auxiliary_interval_PC_CN(E);
assert(~S.nondegenerate && ~S.conditionHolds && S.minEdge==0);
for nonuniform=[false,true]
    r=test_PC_CN_local_solvability(struct('N',32,'T',0.08, ...
        'dtList',[0.02,0.01],'lambda',0.2,'nonuniform',nonuniform, ...
        'makePlots',false,'saveResults',false,'verbose',false));
    for j=1:numel(r)
        assert(all(r{j}.checks.rootResidual<1e-8));
        assert(all(r{j}.checks.conditionHolds));
    end
end
fprintf('PASS: Appendix B identities/derivatives, interval bounds, edge cases, and PC-CN smoke runs.\n');
end
