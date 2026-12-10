function resultsAll = test_PC_CN_local_solvability(opts)
% 二阶 PC-CN 辅助方程验证：附录 B 和定理 4.7。
% Run with no arguments; all dependencies are in this folder.
% Example: test_PC_CN_local_solvability(struct('N',64,'T',0.08, ...
%     'dtList',[0.02,0.01],'makePlots',false));
if nargin<1, opts=struct; end
folder=fileparts(mfilename('fullpath'));
defaults=struct('N',256,'T',1,'dtList',[0.04,0.02,0.01,0.005], ...
    'lambda',0,'nonuniform',false,'nIntervals',128, ...
    'edgeTol',1e-12,'makePlots',true,'saveResults',true, ...
    'visible','on','verbose',true,'fullWindow',[-2,3],'storeAllSteps',false, ...
    'outputDir',fullfile(folder,'results'));
names=fieldnames(opts);
for j=1:numel(names)
    assert(isfield(defaults,names{j}),'Unknown option: %s',names{j});
    defaults.(names{j})=opts.(names{j});
end
opts=defaults;
validateattributes(opts.N,{'numeric'},{'scalar','integer','>=',8});
validateattributes(opts.T,{'numeric'},{'scalar','positive','finite'});
validateattributes(opts.dtList,{'numeric'},{'vector','positive','finite','real'});
validateattributes(opts.lambda,{'numeric'},{'scalar','finite','real'});
validateattributes(opts.nIntervals,{'numeric'},{'scalar','integer','positive'});
validateattributes(opts.edgeTol,{'numeric'},{'scalar','positive','finite'});
validateattributes(opts.fullWindow,{'numeric'},{'vector','numel',2,'finite','real'});
assert(opts.fullWindow(1)<opts.fullWindow(2),'fullWindow must be increasing.');
for dt=opts.dtList(:)'
    M=round(opts.T/dt);
    assert(M>=3 && abs(M*dt-opts.T)<1e-12, ...
        'T must equal an integer multiple of dt, with at least 3 steps.');
end
if opts.saveResults && ~exist(opts.outputDir,'dir'), mkdir(opts.outputDir); end
N=opts.N; lambda=opts.lambda;
resultsAll=cell(numel(opts.dtList),1);
for idt=1:numel(opts.dtList)
    dt=opts.dtList(idt); M=round(opts.T/dt);
    theta=2*pi*(0:N-1)'/N;
    if opts.nonuniform, theta=theta+0.1*sin(theta); end
    X0=[cos(theta),sin(theta)]; 
    k0=ones(N,1); Q0=1;
    U0=initial_velocity_ZEC(N,X0,k0,lambda);
    [X1,k1,~,~,Q1]=richardson_startup_ZEC(dt,N,X0,k0,Q0,U0,lambda);
    [Xm,km,Vm,kgm,Qm]=richardson_startup_ZEC(dt,N,X1,k1,Q1,(X1-X0)/dt,lambda);
    Xm2=X0; Xm1=X1;
    Qhist=nan(M+1,1); Qhist(1:3)=[Q0;Q1;Qm];
    columns={'m','time','Q','a0','a1','a2','F_at_one','dF_at_one', ...
        'delta','sigma','rho','minEdge','L_sample','L_upper','condition', ...
        'nondegenerate','conditionHolds','rootInInterval','rootResidual', ...
        'decompositionError','legacyResidualError','dF_error','ddF_error'};
    data=nan(M-2,numel(columns)); snapshots={};
    plotSteps=unique([2,max(2,round(M/4)),max(2,round(M/2)),M-1]);
    for m=2:M-1
        Ut=(2*Xm-3*Xm1+Xm2)/dt;
        [Xt,kt]=predictor_ZEC_half(dt,N,Xm,km,Qm,(Xm-Xm1)/dt,lambda);
        [Y1,Y2]=corrector_linear_parts_ZEC(dt,N,Xm,km,Vm,kgm,Qm,Xt,kt,Ut,lambda);
        D=auxiliary_coefficients_PC_CN(dt,N,Qm,Xm,km,Xt,kt,Ut,Y1,Y2,lambda);
        F=@(q) auxiliary_evaluate_PC_CN(q,D);
        
        direct=@(q) auxiliary_direct_PC_CN(q,dt,N,Qm,Xm,km,Xt,kt,Ut,Y1,Y2,lambda);
        legacy=@(q) compete_f_second_order_ZEC(q,dt,N,Qm,Xm,km,Xt,kt,Ut,Y1,Y2,lambda);
        probes=linspace(0.5,1.5,15);
        fDirect=arrayfun(direct,probes); 
        fLegacy=arrayfun(legacy,probes);
        mismatch=max(abs(F(probes)-fDirect));
        legacyError=max(abs(fLegacy-fDirect));
        scale=max(1,max(abs(fDirect)));
        assert(mismatch<1e-9*scale && legacyError<1e-9*scale, ...
            'B.1--B.6 residual mismatch at m=%d.',m);
        % Five-point derivative checks use independent B.1 evaluations.
        h=1e-3; f0=direct(1);
        fm2=direct(1-2*h); fm1=direct(1-h);
        fp1=direct(1+h); fp2=direct(1+2*h);
        dfFD=(fm2-8*fm1+8*fp1-fp2)/(12*h);
        ddfFD=(-fp2+16*fp1-30*f0+16*fm1-fm2)/(12*h^2);
        [~,df,ddf]=auxiliary_evaluate_PC_CN(1,D);
        dfError=abs(df-dfFD)/max(1,abs(df));
        ddfError=abs(ddf-ddfFD)/max(1,abs(ddf));
        assert(dfError<1e-6 && ddfError<1e-5,'Analytic derivative mismatch.');
        
        S=auxiliary_interval_PC_CN(D,opts.nIntervals,opts.edgeTol);
        % Prefer the theorem interval. If the sufficient test fails, retain
        % a numerical root near 1, but never label it theoretically unique.
        if S.delta==0
            q=1;
        elseif S.nondegenerate && isfinite(S.left) && ...
                sign(F(S.left))*sign(F(S.right))<=0
            q=fzero(F,[S.left,S.right],optimset('TolX',1e-12,'Display','off'));
        else
            q=fzero(F,1,optimset('TolX',1e-12,'Display','off'));
        end
        rootResidual=abs(direct(q));
        assert(isfinite(q) && rootResidual<1e-8,'Root residual too large at m=%d.',m);
        inside=isfinite(S.rho) && abs(q-1)<=S.rho+1e-12*max(1,S.rho);
        if S.conditionHolds
            assert(inside,'Root outside the interval when condition holds.');
        end
        Qhist(m+2)=q;
        data(m-1,:)=[m,(m+1)*dt,q,D.a,S.Fone,S.dFone,S.delta,S.sigma, ...
            S.rho,S.minEdge,S.L_sample,S.L_upper,S.condition, ...
            S.nondegenerate,S.conditionHolds,inside,rootResidual, ...
            mismatch,legacyError,dfError,ddfError];
        if opts.storeAllSteps || ismember(m,plotSteps)
            snapshots{end+1}=struct('D',D,'check',S,'q',q,'m',m,'time',(m+1)*dt); %#ok<AGROW>
        end
        if opts.verbose
            fprintf('dt=%g m=%d t=%.5f Q=%.12g condition=%.3e <= 0.5: %d, in I: %d, |F|=%.2e\n', ...
                dt,m,(m+1)*dt,q,S.condition,S.conditionHolds,inside,rootResidual);
        end
        [Xnew,knew,Vnew,kgnew]=extract_Y_ZEC(N,Y1+q*Y2);
        Xm2=Xm1; Xm1=Xm; Xm=Xnew;
        km=knew; Vm=Vnew; kgm=kgnew; Qm=q;
    end
    checks=array2table(data,'VariableNames',columns);
    result=struct('dt',dt,'time',(0:M)'*dt,'Q',Qhist, ...
        'checks',checks,'snapshots',{snapshots},'Xfinal',Xm,'kfinal',km);
    resultsAll{idt}=result;
    fprintf('dt=%g: theorem sufficient test %d/%d, max residual %.3e, max |Q-1| %.3e\n', ...
        dt,sum(checks.conditionHolds),height(checks),max(checks.rootResidual),max(abs(Qhist-1)));
    if opts.saveResults
        writetable(checks,fullfile(opts.outputDir,sprintf('checks_dt_%g.csv',dt)));
        save(fullfile(opts.outputDir,sprintf('results_dt_%g.mat',dt)),'result','opts');
    end
end
if opts.makePlots, plot_PC_CN_verification(resultsAll,opts); end
if opts.saveResults, save(fullfile(opts.outputDir,'results_all.mat'),'resultsAll','opts'); end
end
