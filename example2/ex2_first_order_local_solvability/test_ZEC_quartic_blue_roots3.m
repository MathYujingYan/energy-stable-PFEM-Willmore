clearvars; clc;

T=1; N=256; lambda=0; nonuniform=false; dtList=[0.04,0.02,0.01,0.005]; saveFigures=true;
figureFolder=fullfile(fileparts(mfilename('fullpath')),'ZEC_quartic_blue_roots_figures','03_timestep');

numDt=numel(dtList); resultsAll=cell(numDt,1); Qall=cell(numDt,1); timeAll=cell(numDt,1);
for idt=1:numDt
    resultsAll{idt}=zec_run_case(T,N,dtList(idt),lambda,nonuniform);
    Qall{idt}=resultsAll{idt}.Q;
    timeAll{idt}=resultsAll{idt}.time;
end

s=zec_plot_style();
fig=figure('Color','w','Position',[100,100,780,520]); ax=axes(fig); hold(ax,'on');
legendText=cell(numDt,1); h=gobjects(numDt,1);

for idt=1:numDt
    k=mod(idt-1,size(s.colors,1))+1;
    t=[0;timeAll{idt}(:)]; values=[1;Qall{idt}(:)];
    h(idt)=plot(ax,t,values,'Color',s.colors(k,:),'LineStyle',s.lines{k},'LineWidth',2.2,'Marker',s.markers{k},'MarkerSize',6,'MarkerFaceColor','w','MarkerIndices',unique(round(linspace(1,numel(t),9))));
    legendText{idt}=sprintf('\\Delta t = %.3g',dtList(idt));
end

yline(ax,1,':','Color',s.gray,'LineWidth',1.2,'HandleVisibility','off');
xlim(ax,[0,T]);
yl=ylim(ax); pad=0.05*max(diff(yl),1e-5); ylim(ax,yl+[-pad,pad]);

zec_plot_style(ax);
set(ax,'FontSize',14,'FontWeight','bold','LineWidth',1.5,'XScale','linear','YScale','linear');

xlabel(ax,'t','Interpreter','tex','FontSize',14,'FontWeight','bold');
ylabel(ax,'Q(t)','Interpreter','tex','FontSize',14,'FontWeight','bold');

lgd=legend(ax,h,legendText,'Location','northwest','Interpreter','tex','FontSize',12,'FontWeight','bold');

if saveFigures
    if ~exist(figureFolder,'dir'), mkdir(figureFolder); end
    zec_export_figure(fig,figureFolder,'ZEC_Q_different_dt');
    save(fullfile(figureFolder,'results.mat'),'resultsAll','dtList');
end
% clearvars; clc;
% 
% T=1; N=256; lambda=0; nonuniform=false;
% dtList=[0.04,0.02,0.01,0.005]; saveFigures=true;
% figureFolder=fullfile(fileparts(mfilename('fullpath')),'ZEC_quartic_blue_roots_figures','03_timestep');
% 
% numDt=numel(dtList); resultsAll=cell(numDt,1); Qall=cell(numDt,1); timeAll=cell(numDt,1);
% 
% for idt=1:numDt
%     resultsAll{idt}=zec_run_case(T,N,dtList(idt),lambda,nonuniform);
%     Qall{idt}=resultsAll{idt}.Q;
%     timeAll{idt}=resultsAll{idt}.time;
% end
% 
% s=zec_plot_style();
% fig=figure('Color','w','Position',[100,100,780,520]); ax=axes(fig); hold(ax,'on');
% 
% for idt=1:numDt
%     k=mod(idt-1,size(s.colors,1))+1;
%     t=[0;timeAll{idt}]; values=[1;Qall{idt}];
%     plot(ax,t,values, ...
%     'Color',s.colors(k,:), ...
%     'LineStyle',s.lines{k}, ...
%     'LineWidth',2.2, ...
%     'Marker',s.markers{k}, ...
%     'MarkerSize',6, ...
%     'MarkerFaceColor','w', ...
%     'MarkerIndices',unique(round(linspace(1,numel(t),9))));
% end
% 
% yline(ax,1,':','Color',s.gray,'LineWidth',1.2,'HandleVisibility','off');
% xlim(ax,[0,T]);
% 
% xlabel(ax,'t', ...
%     'Interpreter','tex', ...
%     'FontSize',15,'FontWeight','bold');
% 
% ylabel(ax,'Q(t)', ...
%     'Interpreter','tex', ...
%     'FontSize',15,'FontWeight','bold');
% 
% yl=ylim(ax); pad=0.05*max(diff(yl),1e-5); ylim(ax,yl+[-pad,pad]);
% 
% zec_plot_style(ax);
% set(ax,'FontSize',16,'FontWeight','bold','LineWidth',2,'XScale','linear','YScale','linear');
% 
% ax.XLabel.FontWeight='bold'; ax.YLabel.FontWeight='bold';
% 
% lgd = legend(ax, ...
%     {'$\Delta t=0.04$', ...
%      '$\Delta t=0.02$', ...
%      '$\Delta t=0.01$', ...
%      '$\Delta t=0.005$'}, ...
%     'Location','northwest', ...
%     'Interpreter','latex', ...
%     'FontSize',14);
% if saveFigures
%     zec_export_figure(fig,figureFolder,'ZEC_Q_different_dt');
%     save(fullfile(figureFolder,'results.mat'),'resultsAll','dtList');
% end

% % Compare Q(t) for different time steps using exactly the same solver.
% clearvars; clc;
% T=1; N=256; lambda=0; nonuniform=false;
% dtList=[0.04,0.02,0.01,0.005];
% saveFigures=true;
% figureFolder=fullfile(fileparts(mfilename('fullpath')), ...
%     'ZEC_quartic_blue_roots_figures','03_timestep');
% numDt=numel(dtList); resultsAll=cell(numDt,1);
% Qall=cell(numDt,1); timeAll=cell(numDt,1);
% for idt=1:numDt
%     resultsAll{idt}=zec_run_case(T,N,dtList(idt),lambda,nonuniform);
%     Qall{idt}=resultsAll{idt}.Q;
%     timeAll{idt}=resultsAll{idt}.time;
% end
% s=zec_plot_style();
% fig=figure('Color','w','Position',[100,100,780,520]);
% ax=axes(fig); hold(ax,'on');
% for idt=1:numDt
%     k=mod(idt-1,size(s.colors,1))+1;
%     t=[0;timeAll{idt}]; values=[1;Qall{idt}]; % Known initial value Q^0=1.
%     plot(ax,t,values,'Color',s.colors(k,:),'LineStyle',s.lines{k}, ...
%         'LineWidth',1.8,'Marker',s.markers{k},'MarkerSize',5, ...
%         'MarkerFaceColor','w','MarkerIndices',unique(round(linspace(1,numel(t),9))), ...
%         'DisplayName',sprintf('$\\Delta t=%.3g$',dtList(idt)));
% end
% yline(ax,1,':','Color',s.gray,'LineWidth',1,'HandleVisibility','off');
% xlim(ax,[0,T]); xlabel(ax,'$t$'); ylabel(ax,'$Q(t)$');
% % Leave room below Q=1 and above the final marker.
% yl=ylim(ax); pad=0.05*max(diff(yl),1e-5); ylim(ax,yl+[-pad,pad]);
% zec_plot_style(ax);
% legend(ax,'Location','northwest','Interpreter','latex','FontSize',12);
% if saveFigures
%     zec_export_figure(fig,figureFolder,'ZEC_Q_different_dt');
%     save(fullfile(figureFolder,'results.mat'),'resultsAll','dtList');
% end
