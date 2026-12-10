% 二阶 PC-CN：指定时刻的非线性辅助方程及 q=1 附近的根。
% 对应一阶 test_ZEC_quartic_blue_roots.m。可直接点击 Run。
clearvars; clc;
T=1; N=256; dt=0.01; lambda=0; nonuniform=false;
plotSteps=[]; fullWindow=[-2,3]; zoomWindow=[0.5,1.5];
saveFigures=true; autoZoom=true;
figureFolder=fullfile(fileparts(mfilename('fullpath')), ...
    'PC_CN_blue_roots_figures','01_roots');
results=pccn_run_case(T,N,dt,lambda,nonuniform);
M=numel(results.Q);
% plotSteps 是校正步记录的序号：1 对应论文 m=2、t=3*dt。
if isempty(plotSteps), plotSteps=unique([1,round(M/4),round(M/2),M]); end
assert(all(plotSteps>=1 & plotSteps<=M & plotSteps==fix(plotSteps)), ...
    'plotSteps must contain valid integer corrector-record indices.');
locatedRoots=cell(M,1);
for j=plotSteps(:)'
    D=results.snapshots{j}.D;
    F=@(q) auxiliary_evaluate_PC_CN(q,D);
    locatedRoots{j}=pccn_locate_roots(D,fullWindow,results.Q(j));
    pccn_local_plot(F,results.Q(j),locatedRoots{j},results.m(j), ...
        results.time(j),fullWindow,zoomWindow,saveFigures,figureFolder,autoZoom);
end
Qhist=results.Q; time=results.time;
if saveFigures
    save(fullfile(figureFolder,'results.mat'),'results','locatedRoots','plotSteps');
    writetable(results.checks,fullfile(figureFolder,'checks.csv'));
end
