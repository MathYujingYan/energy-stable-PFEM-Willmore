clearvars; clc;

T=1; N=256; lambda=0; nonuniform=false; dtList=[0.04,0.02,0.01,0.005]; saveFigures=true;
figureFolder=fullfile(fileparts(mfilename('fullpath')),'PC_CN_blue_roots_figures','03_timestep');

numDt=numel(dtList); resultsAll=cell(numDt,1); Qall=cell(numDt,1); timeAll=cell(numDt,1);
for idt=1:numDt
    resultsAll{idt}=pccn_run_case(T,N,dtList(idt),lambda,nonuniform);
    Qall{idt}=resultsAll{idt}.Qall;
    timeAll{idt}=resultsAll{idt}.timeAll;
end

s=pccn_plot_style();
fig=figure('Color','w','Position',[100,100,780,520]); ax=axes(fig); hold(ax,'on');

for idt=1:numDt
    k=mod(idt-1,size(s.colors,1))+1;
    t=timeAll{idt}; values=Qall{idt};
    plot(ax,t,values,'Color',s.colors(k,:),'LineStyle',s.lines{k},'LineWidth',2.2,'Marker',s.markers{k},'MarkerSize',6,'MarkerFaceColor','w','MarkerIndices',unique(round(linspace(1,numel(t),9))),'DisplayName',sprintf('\\Delta t = %.3g',dtList(idt)));
end

yline(ax,1,':','Color',s.gray,'LineWidth',1.2,'HandleVisibility','off');
xlim(ax,[0,T]);
yl=ylim(ax); pad=0.05*max(diff(yl),1e-5); ylim(ax,yl+[-pad,pad]);

pccn_plot_style(ax);
set(ax,'FontSize',14,'FontWeight','bold','LineWidth',1.5,'XScale','linear','YScale','linear');

xlabel(ax,'t','Interpreter','tex','FontSize',14,'FontWeight','bold');
ylabel(ax,'Q(t)','Interpreter','tex','FontSize',14,'FontWeight','bold');

lgd=legend(ax,'Location','northeast','Interpreter','tex','FontSize',12,'FontWeight','bold');

if saveFigures
    if ~exist(figureFolder,'dir'), mkdir(figureFolder); end
    pccn_export_figure(fig,figureFolder,'PC_CN_Q_different_dt');
    save(fullfile(figureFolder,'results.mat'),'resultsAll','dtList');
    for idt=1:numDt
        writetable(resultsAll{idt}.checks,fullfile(figureFolder,sprintf('checks_dt_%g.csv',dtList(idt))));
    end
end

% % 二阶 PC-CN：不同时间步长的 Q(t) 对比。
% % 对应一阶 test_ZEC_quartic_blue_roots3.m。可直接点击 Run。
% clearvars; clc;
% T=1; N=256; lambda=0; nonuniform=false;
% dtList=[0.04,0.02,0.01,0.005];
% saveFigures=true;
% figureFolder=fullfile(fileparts(mfilename('fullpath')), ...
%     'PC_CN_blue_roots_figures','03_timestep');
% numDt=numel(dtList); resultsAll=cell(numDt,1);
% Qall=cell(numDt,1); timeAll=cell(numDt,1);
% for idt=1:numDt
%     resultsAll{idt}=pccn_run_case(T,N,dtList(idt),lambda,nonuniform);
%     Qall{idt}=resultsAll{idt}.Qall;
%     timeAll{idt}=resultsAll{idt}.timeAll;
% end
% s=pccn_plot_style();
% fig=figure('Color','w','Position',[100,100,780,520]);
% ax=axes(fig); hold(ax,'on');
% for idt=1:numDt
%     k=mod(idt-1,size(s.colors,1))+1;
%     t=timeAll{idt}; values=Qall{idt}; % Includes Q^0 and two Richardson startup steps.
%     plot(ax,t,values,'Color',s.colors(k,:),'LineStyle',s.lines{k}, ...
%         'LineWidth',1.8,'Marker',s.markers{k},'MarkerSize',5, ...
%         'MarkerFaceColor','w','MarkerIndices',unique(round(linspace(1,numel(t),9))), ...
%         'DisplayName',sprintf('$\\Delta t=%.3g$',dtList(idt)));
% end
% yline(ax,1,':','Color',s.gray,'LineWidth',1,'HandleVisibility','off');
% xlim(ax,[0,T]); xlabel(ax,'$t$'); ylabel(ax,'$Q(t)$');
% % Leave room below Q=1 and above the final marker.
% yl=ylim(ax); pad=0.05*max(diff(yl),1e-5); ylim(ax,yl+[-pad,pad]);
% pccn_plot_style(ax);
% legend(ax,'Location','northwest','Interpreter','latex','FontSize',12);
% if saveFigures
%     pccn_export_figure(fig,figureFolder,'PC_CN_Q_different_dt');
%     save(fullfile(figureFolder,'results.mat'),'resultsAll','dtList');
%     for idt=1:numDt
%         writetable(resultsAll{idt}.checks,fullfile(figureFolder, ...
%             sprintf('checks_dt_%g.csv',dtList(idt))));
%     end
% end
