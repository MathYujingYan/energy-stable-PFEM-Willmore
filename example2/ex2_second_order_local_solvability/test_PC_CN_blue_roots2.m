clearvars; clc;

T=1; N=256; dt=0.01; lambda=0; nonuniform=false; saveFigures=true; zoomWindow=[0.5,1.5];
figureFolder=fullfile(fileparts(mfilename('fullpath')),'PC_CN_blue_roots_figures','02_theorem');
figName='Theorem47_four_subplots';   % LaTeX currently uses Theorem46_four_subplots2 -- rename one of them

results=pccn_run_case(T,N,dt,lambda,nonuniform);
time=results.time(:); Qhist=results.Q(:); rho1=results.rhoLocal(:); condition=results.condition(:);

% ---------------- paper appearance (same settings as the first-order figure) ----------------
% Each 2x2 group is 0.49\linewidth (about 6.4 cm) wide in the paper.
% Export at 13 x 10 cm (twice the printed size): fonts 15--16 pt -> about 7.5 pt,
% line width 2.4 -> about 1.2 pt in print.
exportSize=[13 10];                  % cm (width, height) -- same as the first-order group
FS_tick=15; FS_label=16; FS_title=15; FS_leg=12;
LW=2.4; LW_ref=1.6; MS=6;
blue  =[0.00 0.12 0.50];             % very dark blue
red   =[0.72 0.02 0.02];             % very dark red (replaces orange)
gray  =[0.25 0.25 0.25];             % dark gray reference lines
fillc =[0.78 0.85 0.96];             % light but visible interval shading
Clab='$C_m^{(2)}$'; Cmax=1/2;

% large on-screen window; shrunk to exportSize only while exporting
fig=figure('Color','w','Units','pixels','Position',[100,100,1160,820]);
layout=tiledlayout(fig,2,2,'TileSpacing','tight','Padding','tight');

% (a) sufficient-condition quantity
ax=nexttile(layout); hold(ax,'on');
plot(ax,time,condition,'Color',blue,'LineWidth',LW,'DisplayName',Clab);
conditionYmax=1.12*max(max(condition),eps);
if conditionYmax>=Cmax
    yline(ax,Cmax,'--','Color',gray,'LineWidth',LW_ref,'DisplayName','threshold $1/2$');
end
idxCondition=find(~results.conditionHolds);
if ~isempty(idxCondition)
    plot(ax,time(idxCondition),condition(idxCondition),'o','Color',red,'MarkerFaceColor',red, ...
        'MarkerSize',MS,'DisplayName','violated');
end
xlim(ax,[0,T]); ylim(ax,[0,conditionYmax]);
paper_axes(ax,'(a)','$t$',Clab,FS_tick,FS_label,FS_title);
legend(ax,'Location','northeast','Interpreter','latex','FontSize',FS_leg,'Box','off');

% (b) root deviation and interval radius
ax=nexttile(layout); hold(ax,'on');
plot(ax,time,abs(Qhist-1),'Color',blue,'LineWidth',LW,'DisplayName','$|Q^{m+1}-1|$');
plot(ax,time,rho1,'--','Color',red,'LineWidth',LW,'DisplayName','$\rho_m$');
idxRoot=find(~results.rootInInterval);
if ~isempty(idxRoot)
    plot(ax,time(idxRoot),abs(Qhist(idxRoot)-1),'x','Color',red,'MarkerSize',8,'LineWidth',1.8, ...
        'DisplayName','outside $I_m$');
end
xlim(ax,[0,T]);
paper_axes(ax,'(b)','$t$','',FS_tick,FS_label,FS_title);
legend(ax,'Location','northeast','Interpreter','latex','FontSize',FS_leg,'Box','off');

% (c) computed root and admissible interval
ax=nexttile(layout); hold(ax,'on');
fill(ax,[time;flipud(time)],[1-rho1;flipud(1+rho1)],fillc,'EdgeColor','none','DisplayName','$I_m$');
plot(ax,time,Qhist,'Color',blue,'LineWidth',LW,'DisplayName','$Q^{m+1}$');
yline(ax,1,':','Color',gray,'LineWidth',LW_ref,'HandleVisibility','off');
if ~isempty(idxRoot)
    plot(ax,time(idxRoot),Qhist(idxRoot),'x','Color',red,'MarkerSize',8,'LineWidth',1.8, ...
        'DisplayName','outside $I_m$');
end
xlim(ax,[0,T]);
paper_axes(ax,'(c)','$t$','$Q^{m+1}$',FS_tick,FS_label,FS_title);
legend(ax,'Location','southeast','Interpreter','latex','FontSize',FS_leg,'Box','off');

% (d) local view of the nonlinear function at the final snapshot
ax=nexttile(layout); hold(ax,'on');
assert(~isempty(results.snapshots),'No snapshots are available.');
snapTimes=cellfun(@(x) x.time,results.snapshots);
[~,isnap]=min(abs(snapTimes-T));
snap=results.snapshots{isnap};
D=snap.D; Q=snap.q; tplot=snap.time;
[timeError,mplot]=min(abs(time-tplot));
assert(timeError<1e-10,'Snapshot time does not match results.time.');
if isfield(snap,'check') && isfield(snap.check,'rho'), rho=snap.check.rho; else, rho=rho1(mplot); end
assert(isfinite(rho) && rho>=0,'Invalid interval radius at selected snapshot.');
fprintf('Requested final time T = %.3f\n',T);
fprintf('Actual plotted time = %.3f\n',tplot);
fprintf('Time difference = %.3e\n',abs(tplot-T));

F=@(q) auxiliary_evaluate_PC_CN(q,D);
w=pccn_zoom_window(Q,rho,zoomWindow);
q=sort(unique([linspace(w(1),w(2),1600),1,Q]));
f=F(q); yr=[min(f),max(f)]; yr=yr+[-1,1]*0.08*max(diff(yr),eps);
bounds=1+[-1,1]*rho;
fill(ax,bounds([1,2,2,1]),yr([1,1,2,2]),fillc,'EdgeColor','none','DisplayName','$I_m$');
plot(ax,q,f,'Color',blue,'LineWidth',LW,'DisplayName','$F_m^{(2)}(q)$');
yline(ax,0,'--','Color',gray,'LineWidth',LW_ref,'HandleVisibility','off');
xline(ax,1,':','Color',gray,'LineWidth',LW_ref,'HandleVisibility','off');
plot(ax,Q,F(Q),'o','Color',red,'MarkerFaceColor',red,'MarkerSize',MS,'DisplayName','root');
xlim(ax,w); ylim(ax,yr);
paper_axes(ax,sprintf('(d) $t=%.2f$',tplot),'$q$','$F_m^{(2)}(q)$',FS_tick,FS_label,FS_title);
legend(ax,'Location','northwest','Interpreter','latex','FontSize',FS_leg,'Box','off');

% ---------------- export ----------------
if saveFigures
    if ~exist(figureFolder,'dir'), mkdir(figureFolder); end
    base=fullfile(figureFolder,figName);
    oldUnits=fig.Units; oldPos=fig.Position;                       % remember window
    set(fig,'Units','centimeters','Position',[2 2 exportSize], ...  % shrink only for export
        'PaperUnits','centimeters','PaperSize',exportSize, ...
        'PaperPosition',[0 0 exportSize],'PaperPositionMode','manual');
    drawnow;
    try
        print(fig,[base,'.eps'],'-depsc','-vector'); print(fig,[base,'.pdf'],'-dpdf','-vector');
    catch   % MATLAB older than R2021b
        print(fig,[base,'.eps'],'-depsc','-painters'); print(fig,[base,'.pdf'],'-dpdf','-painters');
    end
    print(fig,[base,'.png'],'-dpng','-r300');
    set(fig,'Units',oldUnits,'Position',oldPos); drawnow;          % restore large window
    save(fullfile(figureFolder,'results.mat'),'results');
    writetable(results.checks,fullfile(figureFolder,'checks.csv'));
end

% =====================================================================
function paper_axes(ax,ttl,xl,yl,fsTick,fsLabel,fsTitle)
% Common style: dark axes, LaTeX labels, short panel label as title.
set(ax,'FontName','Times New Roman','FontSize',fsTick,'TickLabelInterpreter','latex', ...
    'LineWidth',1.2,'Box','on','XGrid','on','YGrid','on','GridAlpha',0.15, ...
    'TickDir','out','XColor',[0 0 0],'YColor',[0 0 0],'Layer','top', ...
    'XScale','linear','YScale','linear');
xlabel(ax,xl,'Interpreter','latex','FontSize',fsLabel);
if ~isempty(yl), ylabel(ax,yl,'Interpreter','latex','FontSize',fsLabel); end
title(ax,ttl,'Interpreter','latex','FontSize',fsTitle,'FontWeight','normal');
end

% clearvars; clc;
%%%%%%%% this is for arxiv
% T=1; N=256; dt=0.01; lambda=0; nonuniform=false; saveFigures=true; zoomWindow=[0.5,1.5];
% figureFolder=fullfile(fileparts(mfilename('fullpath')),'PC_CN_blue_roots_figures','02_theorem');
% 
% results=pccn_run_case(T,N,dt,lambda,nonuniform);
% time=results.time(:); Qhist=results.Q(:); rho1=results.rhoLocal(:); condition=results.condition(:);
% s=pccn_plot_style();
% 
% fig=figure('Color','w','Position',[100,100,1160,820]);
% layout=tiledlayout(fig,2,2,'TileSpacing','compact','Padding','compact');
% 
% ax=nexttile(layout); hold(ax,'on');
% plot(ax,time,condition,'Color',s.blue,'LineWidth',2.2,'DisplayName','C(t)');
% conditionYmax=1.12*max(max(condition),eps);
% if conditionYmax>=0.5
%     yline(ax,0.5,'--','Color',s.gray,'LineWidth',1.3,'DisplayName','C=1/2');
% end
% idxCondition=find(~results.conditionHolds);
% if ~isempty(idxCondition)
%     plot(ax,time(idxCondition),condition(idxCondition),'o','Color',s.orange,'MarkerFaceColor',s.orange,'MarkerSize',6,'DisplayName','Condition fails');
% end
% xlim(ax,[0,T]); ylim(ax,[0,conditionYmax]);
% title(ax,'(a) Sufficient condition: C(t) $\leq$ 1/2','Interpreter','tex','FontSize',15,'FontWeight','bold');
% pccn_plot_style(ax);
% set(ax,'FontSize',14,'FontWeight','bold','LineWidth',1.5,'XScale','linear','YScale','linear');
% xlabel(ax,'t','Interpreter','tex','FontSize',14,'FontWeight','bold');
% ylabel(ax,'C(t)','Interpreter','tex','FontSize',14,'FontWeight','bold');
% lgd=legend(ax,'Location','northeast','Interpreter','tex','FontSize',12,'FontWeight','bold','Box','off');
% %text(ax,0.97,0.82,sprintf('max C = %.3e',max(condition)),'Units','normalized','HorizontalAlignment','right','Interpreter','tex','FontSize',12,'FontWeight','bold');
% 
% ax=nexttile(layout); hold(ax,'on');
% plot(ax,time,abs(Qhist-1),'Color',s.blue,'LineWidth',2.2,'DisplayName','|Q(t)-1|');
% plot(ax,time,rho1,'--','Color',s.orange,'LineWidth',2.2,'DisplayName','\rho(t)');
% idxRoot=find(~results.rootInInterval);
% if ~isempty(idxRoot)
%     plot(ax,time(idxRoot),abs(Qhist(idxRoot)-1),'x','Color',s.orange,'MarkerSize',8,'LineWidth',1.5,'DisplayName','Outside interval');
% end
% xlim(ax,[0,T]);
% title(ax,'(b) Root distance and interval radius','Interpreter','tex','FontSize',15,'FontWeight','bold');
% pccn_plot_style(ax);
% set(ax,'FontSize',14,'FontWeight','bold','LineWidth',1.5,'XScale','linear','YScale','linear');
% xlabel(ax,'t','Interpreter','tex','FontSize',14,'FontWeight','bold');
% ylabel(ax,'Distance / radius','Interpreter','tex','FontSize',14,'FontWeight','bold');
% lgd=legend(ax,'Location','northeast','Interpreter','tex','FontSize',12,'FontWeight','bold','Box','off');
% 
% ax=nexttile(layout); hold(ax,'on');
% fill(ax,[time;flipud(time)],[1-rho1;flipud(1+rho1)],s.light,'EdgeColor','none','DisplayName','[1-\rho(t),1+\rho(t)]');
% plot(ax,time,Qhist,'Color',s.blue,'LineWidth',2.2,'DisplayName','Q(t)');
% yline(ax,1,':','Color',s.gray,'LineWidth',1.2,'HandleVisibility','off');
% if ~isempty(idxRoot)
%     plot(ax,time(idxRoot),Qhist(idxRoot),'x','Color',s.orange,'MarkerSize',8,'LineWidth',1.5,'DisplayName','Outside interval');
% end
% xlim(ax,[0,T]);
% title(ax,'(c) Computed root and admissible interval','Interpreter','tex','FontSize',15,'FontWeight','bold');
% pccn_plot_style(ax);
% set(ax,'FontSize',14,'FontWeight','bold','LineWidth',1.5,'XScale','linear','YScale','linear');
% xlabel(ax,'t','Interpreter','tex','FontSize',14,'FontWeight','bold');
% ylabel(ax,'Q(t)','Interpreter','tex','FontSize',14,'FontWeight','bold');
% lgd=legend(ax,'Location','southeast','Interpreter','tex','FontSize',12,'FontWeight','bold','Box','off');
% 
% ax=nexttile(layout); hold(ax,'on');
% assert(~isempty(results.snapshots),'No snapshots are available.');
% snapTimes=cellfun(@(x) x.time,results.snapshots);
% [~,isnap]=min(abs(snapTimes-T));
% snap=results.snapshots{isnap};
% D=snap.D; Q=snap.q; tplot=snap.time;
% [timeError,mplot]=min(abs(time-tplot));
% assert(timeError<1e-10,'Snapshot time does not match results.time.');
% if isfield(snap,'check') && isfield(snap.check,'rho'), rho=snap.check.rho; else, rho=rho1(mplot); end
% assert(isfinite(rho) && rho>=0,'Invalid interval radius at selected snapshot.');
% fprintf('Requested final time T = %.3f\n',T);
% fprintf('Actual plotted time = %.3f\n',tplot);
% fprintf('Time difference = %.3e\n',abs(tplot-T));
% 
% F=@(q) auxiliary_evaluate_PC_CN(q,D);
% w=pccn_zoom_window(Q,rho,zoomWindow);
% q=sort(unique([linspace(w(1),w(2),1600),1,Q]));
% f=F(q); yr=[min(f),max(f)]; yr=yr+[-1,1]*0.08*max(diff(yr),eps);
% bounds=1+[-1,1]*rho;
% fill(ax,bounds([1,2,2,1]),yr([1,1,2,2]),s.light,'EdgeColor','none','DisplayName','I(t)=[1-\rho,1+\rho]');
% plot(ax,q,f,'Color',s.blue,'LineWidth',2.2,'DisplayName','F(q;t)');
% yline(ax,0,'--','Color',s.gray,'LineWidth',1.2,'HandleVisibility','off');
% xline(ax,1,':','Color',s.gray,'LineWidth',1.2,'HandleVisibility','off');
% plot(ax,Q,F(Q),'o','Color',s.orange,'MarkerFaceColor',s.orange,'MarkerSize',6,'DisplayName','Computed root');
% xlim(ax,w); ylim(ax,yr);
% title(ax,sprintf('(d) Local interval at t=%.3f',tplot),'Interpreter','tex','FontSize',15,'FontWeight','bold');
% pccn_plot_style(ax);
% set(ax,'FontSize',14,'FontWeight','bold','LineWidth',1.5,'XScale','linear','YScale','linear');
% xlabel(ax,'q','Interpreter','tex','FontSize',14,'FontWeight','bold');
% ylabel(ax,'F(q;t)','Interpreter','tex','FontSize',14,'FontWeight','bold');
% lgd=legend(ax,'Location','northwest','Interpreter','tex','FontSize',12,'FontWeight','bold','Box','off');
% 
% if saveFigures
%     if ~exist(figureFolder,'dir'), mkdir(figureFolder); end
%     pccn_export_figure(fig,figureFolder,'Theorem47_four_subplots');
%     save(fullfile(figureFolder,'results.mat'),'results');
%     writetable(results.checks,fullfile(figureFolder,'checks.csv'));
% end
% 
% % 
% % % warningSteps=find(~results.conditionHolds | ~results.rootInInterval);
% % % if isempty(warningSteps)
% % %     [~,mplot]=max(condition); % Show the most restrictive step, not an arbitrary one.
% % % else
% % %     mplot=warningSteps(1);
% % % end
% % % D=results.snapshots{mplot}.D; Q=Qhist(mplot);
% % % Select the snapshot closest to final time T
% % snapTimes=cellfun(@(x) x.time,results.snapshots);
% % 
% % [~,isnap]=min(abs(snapTimes-T));
% % 
% % % Extract the corresponding snapshot
% % snap=results.snapshots{isnap};
% % 
% % D=snap.D;
% % Q=snap.q;
% % tplot=snap.time;
% % 
% % % Find corresponding index in time array
% % [~,mplot]=min(abs(time-tplot));
% % 
% % fprintf('Requested final time T = %.3f\n',T);
% % fprintf('Actual plotted time = %.3f\n',tplot);
% % 
% % F=@(q) auxiliary_evaluate_PC_CN(q,D);
% % w=pccn_zoom_window(Q,rho1(mplot),zoomWindow);
% % q=sort(unique([linspace(w(1),w(2),1600),1,Q]));
% % f=F(q); yr=[min(f),max(f)];
% % yr=yr+[-1,1]*0.08*max(diff(yr),eps);
% % bounds=1+[-1,1]*rho1(mplot);
% % fill(ax,bounds([1,2,2,1]),yr([1,1,2,2]),s.light, ...
% %     'EdgeColor','none','DisplayName','$I(t)=[1-\rho,1+\rho]$');
% % plot(ax,q,f,'Color',s.blue,'LineWidth',2,'DisplayName','$F(q;t)$');
% % yline(ax,0,'--','Color',s.gray,'HandleVisibility','off');
% % xline(ax,1,':','Color',s.gray,'HandleVisibility','off');
% % plot(ax,Q,F(Q),'o','Color',s.orange, ...
% %     'MarkerFaceColor',s.orange,'MarkerSize',6,'DisplayName','Computed root');
% % xlim(ax,w); ylim(ax,yr); xlabel(ax,'$q$'); ylabel(ax,'$F(q;t)$');
% % title(ax,sprintf('(d) Local interval at $t=%.3f$',time(mplot)));
% % pccn_plot_style(ax);
% % legend(ax,'Location','northwest','Interpreter','latex','Box','off');
% % if saveFigures
% %     pccn_export_figure(fig,figureFolder,'Theorem47_four_subplots');
% %     save(fullfile(figureFolder,'results.mat'),'results');
% %     writetable(results.checks,fullfile(figureFolder,'checks.csv'));
% % end
