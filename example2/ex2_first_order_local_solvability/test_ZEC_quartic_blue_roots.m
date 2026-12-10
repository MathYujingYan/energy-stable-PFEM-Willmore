% Quartic curves and the root near q=1 at selected times.
clearvars; clc;
T=1; N=256; dt=0.01; lambda=0; 
nonuniform=false;
plotSteps=[]; fullWindow=[-2,3]; zoomWindow=[0.5,1.5];
saveFigures=true;
autoZoom=true;
figureFolder=fullfile(fileparts(mfilename('fullpath')), ...
    'ZEC_quartic_blue_roots_figures','01_roots');
results=zec_run_case(T,N,dt,lambda,nonuniform);
M=numel(results.Q);
if isempty(plotSteps), plotSteps=unique([1,round(M/4),round(M/2),M]); end
assert(all(plotSteps>=1 & plotSteps<=M & plotSteps==fix(plotSteps)), ...
    'plotSteps must contain valid integer step indices.');
for m=plotSteps(:)'
    a=results.coefficients(m,:);
    local_plot(@(q) polyval(fliplr(a),q),a,results.Q(m), ...
        results.realRoots{m},m,results.time(m),fullWindow,zoomWindow, ...
        saveFigures,figureFolder,autoZoom);
end
Qhist=results.Q; % Retained for convenient inspection in the workspace.
if saveFigures, save(fullfile(figureFolder,'results.mat'),'results'); end
