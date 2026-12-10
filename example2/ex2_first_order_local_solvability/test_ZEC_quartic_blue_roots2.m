clearvars; clc;

T=1; N=256; dt=0.01; lambda=0; nonuniform=false;
saveFigures=true; zoomWindow=[0.5,1.5];
schemeOrder=1;   % 1 -> C_m^{(1)} (Theorem 4.6),  2 -> C_m^{(2)} (Theorem 4.7)
figureFolder=fullfile(fileparts(mfilename('fullpath')),'ZEC_quartic_blue_roots_figures','02_theorem');

results=zec_run_case(T,N,dt,lambda,nonuniform);
time=results.time; Qhist=results.Q; rho1=results.rhoLocal; condition=results.condition;

% ---------------- paper appearance ----------------
% In the paper each 2x2 group is 0.49\linewidth (about 6.4 cm) wide.
% We draw at 13 x 10 cm (about twice the printed size), so fonts of 14--15 pt
% appear as about 7 pt and lines of 2.4 as about 1.2 pt in print.
exportSize=[13 10];                  % cm (width, height) -- same for both groups
FS_tick=15; FS_label=16; FS_title=15; FS_leg=12;
LW=2.4; LW_ref=1.6; LW_axes=1.2; MS=6;
blue  =[0.00 0.12 0.50];             % very dark blue
red   =[0.72 0.02 0.02];             % very dark red (replaces orange)
gray  =[0.25 0.25 0.25];             % dark gray reference lines
fillc =[0.78 0.85 0.96];             % light but visible interval shading
if schemeOrder==1, Clab='$C_m^{(1)}$'; Cmax=1;   else, Clab='$C_m^{(2)}$'; Cmax=1/2; end
Cthr=sprintf('threshold %s',num2str(Cmax));

fig=figure('Color','w','Units','pixels','Position',[100,100,1160,820]);   % large on-screen window
layout=tiledlayout(fig,2,2,'TileSpacing','tight','Padding','tight');

% (a) sufficient-condition quantity
ax=nexttile(layout); hold(ax,'on');
plot(ax,time,condition,'Color',blue,'LineWidth',LW,'DisplayName',Clab);
yline(ax,Cmax,'--','Color',gray,'LineWidth',LW_ref,'DisplayName',Cthr);
idx=find(~results.conditionHolds);
if ~isempty(idx)
    plot(ax,time(idx),condition(idx),'o','Color',red,'MarkerFaceColor',red,'MarkerSize',MS,'DisplayName','violated');
end
xlim(ax,[0,T]); ylim(ax,[0,1.15*max([Cmax;condition(:)])]);
paper_axes(ax,'(a)','$t$',Clab,FS_tick,FS_label,FS_title);
legend(ax,'Location','northwest','Interpreter','latex','FontSize',FS_leg,'Box','off');

% (b) root deviation and interval radius
ax=nexttile(layout); hold(ax,'on');
plot(ax,time,abs(Qhist-1),'Color',blue,'LineWidth',LW,'DisplayName','$|Q^{m+1}-1|$');
plot(ax,time,rho1,'--','Color',red,'LineWidth',LW,'DisplayName','$\rho_m$');
idx=find(~results.rootInInterval);
if ~isempty(idx)
    plot(ax,time(idx),abs(Qhist(idx)-1),'x','Color',red,'MarkerSize',8,'LineWidth',1.8,'DisplayName','outside $I_m$');
end
xlim(ax,[0,T]);
paper_axes(ax,'(b)','$t$','',FS_tick,FS_label,FS_title);
legend(ax,'Location','northwest','Interpreter','latex','FontSize',FS_leg,'Box','off');

% (c) computed root and admissible interval
ax=nexttile(layout); hold(ax,'on');
fill(ax,[time;flipud(time)],[1-rho1;flipud(1+rho1)],fillc,'EdgeColor','none','DisplayName','$I_m$');
plot(ax,time,Qhist,'Color',blue,'LineWidth',LW,'DisplayName','$Q^{m+1}$');
yline(ax,1,':','Color',gray,'LineWidth',LW_ref,'HandleVisibility','off');
if ~isempty(idx)
    plot(ax,time(idx),Qhist(idx),'x','Color',red,'MarkerSize',8,'LineWidth',1.8,'DisplayName','outside $I_m$');
end
xlim(ax,[0,T]);
paper_axes(ax,'(c)','$t$','$Q^{m+1}$',FS_tick,FS_label,FS_title);
legend(ax,'Location','southwest','Interpreter','latex','FontSize',FS_leg,'Box','off');

% (d) local view of the nonlinear function
ax=nexttile(layout); hold(ax,'on');
warningSteps=find(~results.conditionHolds | ~results.rootInInterval);
if isempty(warningSteps), [~,mplot]=max(condition); else, mplot=warningSteps(1); end
a=results.coefficients(mplot,:); Q=Qhist(mplot);
w=zec_zoom_window(Q,rho1(mplot),zoomWindow);
q=sort(unique([linspace(w(1),w(2),1600),1,Q]));
f=polyval(fliplr(a),q);
yr=[min(f),max(f)]; yr=yr+[-1,1]*0.08*max(diff(yr),eps);
bounds=1+[-1,1]*rho1(mplot);
fill(ax,bounds([1,2,2,1]),yr([1,1,2,2]),fillc,'EdgeColor','none','DisplayName','$I_m$');
plot(ax,q,f,'Color',blue,'LineWidth',LW,'DisplayName','$F_m(q)$');
yline(ax,0,'--','Color',gray,'LineWidth',LW_ref,'HandleVisibility','off');
xline(ax,1,':','Color',gray,'LineWidth',LW_ref,'HandleVisibility','off');
plot(ax,Q,polyval(fliplr(a),Q),'o','Color',red,'MarkerFaceColor',red,'MarkerSize',MS,'DisplayName','root');
xlim(ax,w); ylim(ax,yr);
paper_axes(ax,sprintf('(d) $t=%.2f$',time(mplot)),'$q$','$F_m(q)$',FS_tick,FS_label,FS_title);
legend(ax,'Location','northwest','Interpreter','latex','FontSize',FS_leg,'Box','off');

if saveFigures
    if ~exist(figureFolder,'dir'), mkdir(figureFolder); end
    if schemeOrder==1, name='Theorem46_four_subplots'; else, name='Theorem46_four_subplots2'; end
    base=fullfile(figureFolder,name);
    % fixed size, no automatic cropping -> both groups have identical size
    oldUnits=fig.Units; oldPos=fig.Position;          % remember window
    set(fig,'Units','centimeters','Position',[2 2 exportSize], ...   % shrink only for export
        'PaperUnits','centimeters','PaperSize',exportSize, ...
        'PaperPosition',[0 0 exportSize],'PaperPositionMode','manual');
    drawnow;
    try
        print(fig,[base,'.eps'],'-depsc','-vector'); print(fig,[base,'.pdf'],'-dpdf','-vector');
    catch   % MATLAB older than R2021b
        print(fig,[base,'.eps'],'-depsc','-painters'); print(fig,[base,'.pdf'],'-dpdf','-painters');
    end
    print(fig,[base,'.png'],'-dpng','-r300');
    set(fig,'Units',oldUnits,'Position',oldPos); drawnow;   % restore large window
    save(fullfile(figureFolder,'results.mat'),'results');
end

% =====================================================================
function paper_axes(ax,ttl,xl,yl,fsTick,fsLabel,fsTitle)
% Common style: dark axes, LaTeX labels, short panel label as title.
set(ax,'FontName','Times New Roman','FontSize',fsTick,'TickLabelInterpreter','latex', ...
    'LineWidth',1.2,'Box','on','XGrid','on','YGrid','on','GridAlpha',0.15, ...
    'TickDir','out','XColor',[0 0 0],'YColor',[0 0 0],'Layer','top');
xlabel(ax,xl,'Interpreter','latex','FontSize',fsLabel);
if ~isempty(yl), ylabel(ax,yl,'Interpreter','latex','FontSize',fsLabel); end
title(ax,ttl,'Interpreter','latex','FontSize',fsTitle,'FontWeight','normal');
end

% clearvars; clc;
%%%%%%%% this is for arxiv
% T=1; N=256; dt=0.01; lambda=0; nonuniform=false;
% saveFigures=true; zoomWindow=[0.5,1.5];
% figureFolder=fullfile(fileparts(mfilename('fullpath')),'ZEC_quartic_blue_roots_figures','02_theorem');
% 
% results=zec_run_case(T,N,dt,lambda,nonuniform);
% 
% time=results.time; Qhist=results.Q; rho1=results.rhoLocal; condition=results.condition;
% s=zec_plot_style();
% 
% fig=figure('Color','w','Position',[100,100,1160,820]);
% layout=tiledlayout(fig,2,2,'TileSpacing','compact','Padding','compact');
% 
% ax=nexttile(layout); hold(ax,'on');
% plot(ax,time,condition,'Color',s.blue,'LineWidth',2.2,'DisplayName','C(t)');
% yline(ax,1,'--','Color',s.gray,'LineWidth',1.3,'DisplayName','C=1');
% idx=find(~results.conditionHolds);
% if ~isempty(idx)
%     plot(ax,time(idx),condition(idx),'o','Color',s.orange,'MarkerFaceColor',s.orange,'DisplayName','Condition fails');
% end
% xlim(ax,[0,T]); ylim(ax,[0,1.12*max([1;condition(:)])]);
% title(ax,'(a) Sufficient condition: C(t) $\leq$ 1','Interpreter','tex','FontSize',15,'FontWeight','bold');
% zec_plot_style(ax);
% set(ax,'FontSize',14,'FontWeight','bold','LineWidth',1.5);
% xlabel(ax,'t','Interpreter','tex','FontSize',14,'FontWeight','bold');
% ylabel(ax,'C(t)','Interpreter','tex','FontSize',14,'FontWeight','bold');
% lgd=legend(ax,'Location','northwest','Interpreter','tex','FontSize',12,'FontWeight','bold','Box','off');
% 
% ax=nexttile(layout); hold(ax,'on');
% plot(ax,time,abs(Qhist-1),'Color',s.blue,'LineWidth',2.2,'DisplayName','|Q(t)-1|');
% plot(ax,time,rho1,'--','Color',s.orange,'LineWidth',2.2,'DisplayName','\rho(t)');
% idx=find(~results.rootInInterval);
% if ~isempty(idx)
%     plot(ax,time(idx),abs(Qhist(idx)-1),'x','Color',s.orange,'MarkerSize',8,'LineWidth',1.5,'DisplayName','Outside interval');
% end
% xlim(ax,[0,T]);
% title(ax,'(b) Root distance and interval radius','Interpreter','tex','FontSize',15,'FontWeight','bold');
% zec_plot_style(ax);
% set(ax,'FontSize',14,'FontWeight','bold','LineWidth',1.5);
% xlabel(ax,'t','Interpreter','tex','FontSize',14,'FontWeight','bold');
% ylabel(ax,'Distance and radius','Interpreter','tex','FontSize',14,'FontWeight','bold');
% lgd=legend(ax,'Location','northwest','Interpreter','tex','FontSize',12,'FontWeight','bold','Box','off');
% 
% ax=nexttile(layout); hold(ax,'on');
% fill(ax,[time;flipud(time)],[1-rho1;flipud(1+rho1)],s.light,'EdgeColor','none','DisplayName','[1-\rho(t),1+\rho(t)]');
% plot(ax,time,Qhist,'Color',s.blue,'LineWidth',2.2,'DisplayName','Q(t)');
% yline(ax,1,':','Color',s.gray,'LineWidth',1.2,'HandleVisibility','off');
% if ~isempty(idx)
%     plot(ax,time(idx),Qhist(idx),'x','Color',s.orange,'LineWidth',1.5,'DisplayName','Outside interval');
% end
% xlim(ax,[0,T]);
% title(ax,'(c) Computed root and admissible interval','Interpreter','tex','FontSize',15,'FontWeight','bold');
% zec_plot_style(ax);
% set(ax,'FontSize',14,'FontWeight','bold','LineWidth',1.5);
% xlabel(ax,'t','Interpreter','tex','FontSize',14,'FontWeight','bold');
% ylabel(ax,'Q(t)','Interpreter','tex','FontSize',14,'FontWeight','bold');
% lgd=legend(ax,'Location','southwest','Interpreter','tex','FontSize',12,'FontWeight','bold','Box','off');
% 
% ax=nexttile(layout); hold(ax,'on');
% warningSteps=find(~results.conditionHolds | ~results.rootInInterval);
% if isempty(warningSteps)
%     [~,mplot]=max(condition);
% else
%     mplot=warningSteps(1);
% end
% a=results.coefficients(mplot,:); Q=Qhist(mplot);
% w=zec_zoom_window(Q,rho1(mplot),zoomWindow);
% q=sort(unique([linspace(w(1),w(2),1600),1,Q]));
% f=polyval(fliplr(a),q);
% yr=[min(f),max(f)]; yr=yr+[-1,1]*0.08*max(diff(yr),eps);
% bounds=1+[-1,1]*rho1(mplot);
% fill(ax,bounds([1,2,2,1]),yr([1,1,2,2]),s.light,'EdgeColor','none','DisplayName','I(t)=[1-\rho,1+\rho]');
% plot(ax,q,f,'Color',s.blue,'LineWidth',2.2,'DisplayName','F(q;t)');
% yline(ax,0,'--','Color',s.gray,'HandleVisibility','off');
% xline(ax,1,':','Color',s.gray,'HandleVisibility','off');
% plot(ax,Q,polyval(fliplr(a),Q),'o','Color',s.orange,'MarkerFaceColor',s.orange,'MarkerSize',6,'DisplayName','Computed root');
% xlim(ax,w); ylim(ax,yr);
% title(ax,sprintf('(d) Local interval at t=%.3f',time(mplot)),'Interpreter','tex','FontSize',15,'FontWeight','bold');
% zec_plot_style(ax);
% set(ax,'FontSize',14,'FontWeight','bold','LineWidth',1.5);
% xlabel(ax,'q','Interpreter','tex','FontSize',14,'FontWeight','bold');
% ylabel(ax,'F(q;t)','Interpreter','tex','FontSize',14,'FontWeight','bold');
% lgd=legend(ax,'Location','northwest','Interpreter','tex','FontSize',12,'FontWeight','bold','Box','off');
% 
% if saveFigures
%     zec_export_figure(fig,figureFolder,'Theorem46_four_subplots');
%     save(fullfile(figureFolder,'results.mat'),'results');
% end
% % % Verification of the implemented Theorem 4.6 condition and root interval.
% % clearvars; clc;
% % T=1; N=256; dt=0.01; lambda=0; nonuniform=false;
% % saveFigures=true; zoomWindow=[0.5,1.5];
% % figureFolder=fullfile(fileparts(mfilename('fullpath')), ...
% %     'ZEC_quartic_blue_roots_figures','02_theorem');
% % results=zec_run_case(T,N,dt,lambda,nonuniform);
% % time=results.time; Qhist=results.Q; rho1=results.rhoLocal;
% % condition=results.condition; s=zec_plot_style();
% % fig=figure('Color','w','Position',[100,100,1160,820]);
% % layout=tiledlayout(fig,2,2,'TileSpacing','compact','Padding','compact');
% % 
% % ax=nexttile(layout); hold(ax,'on');
% % plot(ax,time,condition,'Color',s.blue,'LineWidth',2,'DisplayName','$C(t)$');
% % yline(ax,1,'--','Color',s.gray,'LineWidth',1.3,'DisplayName','$C=1$');
% % idx=find(~results.conditionHolds);
% % if ~isempty(idx)
% %     plot(ax,time(idx),condition(idx),'o','Color',s.orange, ...
% %         'MarkerFaceColor',s.orange,'DisplayName','Condition fails');
% % end
% % xlim(ax,[0,T]); ylim(ax,[0,1.12*max([1;condition])]);
% % xlabel(ax,'$t$'); ylabel(ax,'$C(t)$');
% % title(ax,'(a) Sufficient condition: $C(t)\leq 1$');
% % zec_plot_style(ax);
% % legend(ax,'Location','northwest','Interpreter','latex','Box','off');
% % %text(ax,0.97,0.82,sprintf('$\\max C=%.4f$',max(condition)), ...
% %  %   'Units','normalized','HorizontalAlignment','right', ...
% %   %  'Interpreter','latex','FontSize',12);
% % 
% % ax=nexttile(layout); hold(ax,'on');
% % plot(ax,time,abs(Qhist-1),'Color',s.blue,'LineWidth',2,'DisplayName','$|Q(t)-1|$');
% % plot(ax,time,rho1,'--','Color',s.orange,'LineWidth',2,'DisplayName','$\rho(t)$');
% % idx=find(~results.rootInInterval);
% % if ~isempty(idx)
% %     plot(ax,time(idx),abs(Qhist(idx)-1),'x','Color',s.orange, ...
% %         'MarkerSize',8,'LineWidth',1.5,'DisplayName','Outside interval');
% % end
% % xlim(ax,[0,T]); xlabel(ax,'$t$'); ylabel(ax,'Distance and radius');
% % title(ax,'(b) Root distance and interval radius');
% % zec_plot_style(ax);
% % legend(ax,'Location','northwest','Interpreter','latex','Box','off');
% % 
% % ax=nexttile(layout); hold(ax,'on');
% % fill(ax,[time;flipud(time)],[1-rho1;flipud(1+rho1)],s.light, ...
% %     'EdgeColor','none','DisplayName','$[1-\rho(t),1+\rho(t)]$');
% % plot(ax,time,Qhist,'Color',s.blue,'LineWidth',2,'DisplayName','$Q(t)$');
% % yline(ax,1,':','Color',s.gray,'LineWidth',1.2,'HandleVisibility','off');
% % if ~isempty(idx)
% %     plot(ax,time(idx),Qhist(idx),'x','Color',s.orange,'LineWidth',1.5, ...
% %         'DisplayName','Outside interval');
% % end
% % xlim(ax,[0,T]); xlabel(ax,'$t$'); ylabel(ax,'$Q(t)$');
% % title(ax,'(c) Computed root and admissible interval');
% % zec_plot_style(ax);
% % legend(ax,'Location','southwest','Interpreter','latex','Box','off');
% % 
% % ax=nexttile(layout); hold(ax,'on');
% % warningSteps=find(~results.conditionHolds | ~results.rootInInterval);
% % if isempty(warningSteps)
% %     [~,mplot]=max(condition); % Show the most restrictive step, not an arbitrary one.
% % else
% %     mplot=warningSteps(1);
% % end
% % a=results.coefficients(mplot,:); Q=Qhist(mplot);
% % w=zec_zoom_window(Q,rho1(mplot),zoomWindow);
% % q=sort(unique([linspace(w(1),w(2),1600),1,Q]));
% % f=polyval(fliplr(a),q); yr=[min(f),max(f)];
% % yr=yr+[-1,1]*0.08*max(diff(yr),eps);
% % bounds=1+[-1,1]*rho1(mplot);
% % fill(ax,bounds([1,2,2,1]),yr([1,1,2,2]),s.light, ...
% %     'EdgeColor','none','DisplayName','$I(t)=[1-\rho,1+\rho]$');
% % plot(ax,q,f,'Color',s.blue,'LineWidth',2,'DisplayName','$F(q;t)$');
% % yline(ax,0,'--','Color',s.gray,'HandleVisibility','off');
% % xline(ax,1,':','Color',s.gray,'HandleVisibility','off');
% % plot(ax,Q,polyval(fliplr(a),Q),'o','Color',s.orange, ...
% %     'MarkerFaceColor',s.orange,'MarkerSize',6,'DisplayName','Computed root');
% % xlim(ax,w); ylim(ax,yr); xlabel(ax,'$q$'); ylabel(ax,'$F(q;t)$');
% % title(ax,sprintf('(d) Local interval at $t=%.3f$',time(mplot)));
% % zec_plot_style(ax);
% % legend(ax,'Location','northwest','Interpreter','latex','Box','off');
% % if saveFigures
% %     zec_export_figure(fig,figureFolder,'Theorem46_four_subplots');
% %     save(fullfile(figureFolder,'results.mat'),'results');
% % end
