function fig=local_plot(Fpoly,~,Q,rr,m,t,fullWindow,zoomWindow,saveFigures,folder,autoZoom)
if nargin<11, autoZoom=true; end
s=zec_plot_style();

fig=figure('Color','w','Position',[100,100,1160,450]);
layout=tiledlayout(fig,1,2,'TileSpacing','compact','Padding','compact');
h1=[]; h2=[]; h3=[];

for panel=1:2
    ax=nexttile(layout); hold(ax,'on');
    if panel==1
        allx=[rr(:);Q;1;fullWindow(:)];
        margin=0.06*max(max(allx)-min(allx),1);
        w=[min(allx)-margin,max(allx)+margin];
    elseif autoZoom
        w=zec_zoom_window(Q,0,zoomWindow);
    else
        w=zoomWindow;
    end
    q=sort(unique([linspace(w(1),w(2),1600),1,Q]));
    hp=plot(ax,q,Fpoly(q),'Color',s.blue,'LineWidth',2.2,'DisplayName','F(q;t)');
    yline(ax,0,'--','Color',s.gray,'LineWidth',1.2,'HandleVisibility','off');
    xline(ax,1,':','Color',s.gray,'LineWidth',1.2,'HandleVisibility','off');
    inside=rr(rr>=w(1) & rr<=w(2)); hr=[];
    if ~isempty(inside)
        hr=plot(ax,inside,zeros(size(inside)),'o','Color',s.blue,'MarkerFaceColor','w','MarkerSize',10,'LineWidth',1.5,'DisplayName','Real roots');
    end
    hc=plot(ax,Q,Fpoly(Q),'o','Color',s.orange,'MarkerFaceColor',s.orange,'MarkerSize',6,'DisplayName','Computed root');
    if panel==1, h1=hp; h2=hr; h3=hc; end
    xlim(ax,w);
    if panel==1
        title(ax,'(a) Quartic auxiliary equation','Interpreter','tex','FontSize',15,'FontWeight','bold');
    else
        title(ax,'(b) Root near q=1','Interpreter','tex','FontSize',15,'FontWeight','bold');
    end
    zec_plot_style(ax);
    set(ax,'FontSize',14,'FontWeight','bold','LineWidth',1.5,'XScale','linear','YScale','linear');
    xlabel(ax,'q','Interpreter','tex','FontSize',14,'FontWeight','bold');
    ylabel(ax,'F(q;t)','Interpreter','tex','FontSize',14,'FontWeight','bold');
end

if ~isempty(h2)
    legendHandles=[h1,h2,h3]; legendLabels={'F(q;t)','Real roots','Computed root'};
else
    legendHandles=[h1,h3]; legendLabels={'F(q;t)','Computed root'};
end
lgd=legend(legendHandles,legendLabels,'Interpreter','tex','FontSize',12,'FontWeight','bold','Orientation','horizontal','Box','off');
lgd.Layout.Tile='south';

sgtitle(layout,sprintf('t=%.3f',t),'Interpreter','tex','FontSize',15,'FontWeight','bold');

if saveFigures
    zec_export_figure(fig,folder,sprintf('quartic_step_%04d',m));
end
end
% function fig=local_plot(Fpoly,~,Q,rr,m,t,fullWindow,zoomWindow,saveFigures,folder,autoZoom)
% if nargin<11, autoZoom=true; end
% s=zec_plot_style();
% 
% fig=figure('Color','w','Position',[100,100,1160,450]);
% layout=tiledlayout(fig,1,2,'TileSpacing','compact','Padding','compact');
% h1=[]; h2=[]; h3=[];
% 
% for panel=1:2
%     ax=nexttile(layout); hold(ax,'on');
%     if panel==1
%         allx=[rr(:);Q;1;fullWindow(:)];
%         margin=0.06*max(max(allx)-min(allx),1);
%         w=[min(allx)-margin,max(allx)+margin];
%     elseif autoZoom
%         w=zec_zoom_window(Q,0,zoomWindow);
%     else
%         w=zoomWindow;
%     end
%     q=sort(unique([linspace(w(1),w(2),1600),1,Q]));
%     hp=plot(ax,q,Fpoly(q),'Color',s.blue,'LineWidth',2.2,'DisplayName','F(q;t)');
%     yline(ax,0,'--','Color',s.gray,'LineWidth',1.2,'HandleVisibility','off');
%     xline(ax,1,':','Color',s.gray,'LineWidth',1.2,'HandleVisibility','off');
%     inside=rr(rr>=w(1) & rr<=w(2)); hr=[];
%     if ~isempty(inside)
%         hr=plot(ax,inside,zeros(size(inside)),'o','Color',s.blue,'MarkerFaceColor','w','MarkerSize',10,'LineWidth',1.5,'DisplayName','Real roots');
%     end
%     hc=plot(ax,Q,Fpoly(Q),'o','Color',s.orange,'MarkerFaceColor',s.orange,'MarkerSize',6,'DisplayName','Computed root');
%     if panel==1, h1=hp; h2=hr; h3=hc; end
%     xlim(ax,w);
%     if panel==1
%         title(ax,'(a) Nonlinear auxiliary equation','Interpreter','tex','FontSize',15,'FontWeight','bold');
%     else
%         title(ax,'(b) Root near q=1','Interpreter','tex','FontSize',15,'FontWeight','bold');
%      %   text(ax,0.04,0.94,sprintf('Q=%.8f',Q),'Units','normalized','Interpreter','tex','FontSize',13,'FontWeight','bold','VerticalAlignment','top');
%     end
%     zec_plot_style(ax);
%     set(ax,'FontSize',14,'FontWeight','bold','LineWidth',1.5,'XScale','linear','YScale','linear');
%     xlabel(ax,'q','Interpreter','tex','FontSize',14,'FontWeight','bold');
%     ylabel(ax,'F(q;t)','Interpreter','tex','FontSize',14,'FontWeight','bold');
% end
% 
% if ~isempty(h2)
%     legendHandles=[h1,h2,h3]; legendLabels={'F(q;t)','Real roots','Computed root'};
% else
%     legendHandles=[h1,h3]; legendLabels={'F(q;t)','Computed root'};
% end
% lgd=legend(legendHandles,legendLabels,'Interpreter','tex','FontSize',12,'FontWeight','bold','Orientation','horizontal','Box','off');
% lgd.Layout.Tile='south';
% 
% sgtitle(layout,sprintf('t=%.3f',t),'Interpreter','tex','FontSize',15,'FontWeight','bold');
% 
% if saveFigures
%     zec_export_figure(fig,folder,sprintf('quartic_step_%04d',m));
% end
% end
% function fig=local_plot(Fpoly,~,Q,rr,m,t,fullWindow,zoomWindow,saveFigures,folder,autoZoom)
% if nargin<11, autoZoom=true; end
% s=zec_plot_style();
% 
% fig=figure('Color','w','Position',[100,100,1160,450]);
% layout=tiledlayout(fig,1,2,'TileSpacing','compact','Padding','compact');
% 
% for panel=1:2
%     ax=nexttile(layout); hold(ax,'on');
%     if panel==1
%         allx=[rr(:);Q;1;fullWindow(:)];
%         margin=0.06*max(max(allx)-min(allx),1);
%         w=[min(allx)-margin,max(allx)+margin];
%     elseif autoZoom
%         w=zec_zoom_window(Q,0,zoomWindow);
%     else
%         w=zoomWindow;
%     end
%     set(ax,'FontSize',14,...
%        'FontWeight','bold',...
%        'LineWidth',1.5,...
%        'XScale','linear',...
%        'YScale','linear');
%     q=sort(unique([linspace(w(1),w(2),1600),1,Q]));
%     plot(ax,q,Fpoly(q),'Color',s.blue,'LineWidth',2,'DisplayName','$F(q;t)$');
%     yline(ax,0,'--','Color',s.gray,'LineWidth',1,'HandleVisibility','off');
%     xline(ax,1,':','Color',s.gray,'LineWidth',1,'HandleVisibility','off');
%     inside=rr(rr>=w(1) & rr<=w(2));
%     if ~isempty(inside)
%         plot(ax,inside,zeros(size(inside)),'o','Color',s.blue,'MarkerFaceColor','w','MarkerSize',10,'LineWidth',1.4,'DisplayName','Real roots');
%     end
% 
%     plot(ax,Q,Fpoly(Q),'o','Color',s.orange,'MarkerFaceColor',s.orange,'MarkerSize',5,'DisplayName','Computed root');
%     xlim(ax,w);
%     xlabel(ax,'$q$','Interpreter','latex','FontSize',14);
%     ylabel(ax,'$F(q;t)$','Interpreter','latex','FontSize',14);
%     if panel==1
%         title(ax,'(a) Full polynomial','FontSize',15,'FontWeight','bold');
%     else
%         title(ax,'(b) Root near $q=1$','Interpreter','latex','FontSize',15,'FontWeight','bold');
%         text(ax,0.04,0.94,sprintf('$Q=%.8f$',Q),'Units','normalized','Interpreter','latex','FontSize',12,'VerticalAlignment','top');
%     end
%     zec_plot_style(ax);
%     set(ax,'FontWeight','bold','FontSize',12,'LineWidth',1.5);
%     ax.XLabel.FontWeight='bold';
%     ax.YLabel.FontWeight='bold';
%     % lgd=legend(ax,'Location','southoutside','Orientation','horizontal','Interpreter','latex','FontSize',12,'Box','off');
%     % lgd.FontWeight='bold';
% end
% % One shared legend for both panels
% 
% lgd = legend(ax, ...
%     {'$F(q;t)$', ...
%      'Real roots', ...
%      'Computed root'}, ...
%     'Interpreter','latex', ...
%     'FontSize',12, ...
%     'FontWeight','bold', ...
%     'Orientation','horizontal');
% 
% lgd.Layout.Tile = 'south';
% 
% sgtitle(layout,sprintf('$t=%.3f$',t),'Interpreter','latex','FontSize',15,'FontWeight','bold');
% 
% if saveFigures
%     zec_export_figure(fig,folder,sprintf('quartic_step_%04d',m));
% end
% end
% 
% % function fig=local_plot(Fpoly,~,Q,rr,m,t,fullWindow,zoomWindow,saveFigures,folder,autoZoom)
% % % Unified overview and local root plot. Existing ten-argument calls work.
% % if nargin<11, autoZoom=true; end
% % s=zec_plot_style();
% % fig=figure('Color','w','Position',[100,100,1160,450]);
% % layout=tiledlayout(fig,1,2,'TileSpacing','compact','Padding','compact');
% % for panel=1:2
% %     ax=nexttile(layout); hold(ax,'on');
% %     if panel==1
% %         allx=[rr(:);Q;1;fullWindow(:)];
% %         margin=0.06*max(max(allx)-min(allx),1);
% %         w=[min(allx)-margin,max(allx)+margin];
% %     elseif autoZoom
% %         w=zec_zoom_window(Q,0,zoomWindow);
% %     else
% %         w=zoomWindow;
% %     end
% %     q=sort(unique([linspace(w(1),w(2),1600),1,Q]));
% %     plot(ax,q,Fpoly(q),'Color',s.blue,'LineWidth',2,'DisplayName','$F(q;t)$');
% %     yline(ax,0,'--','Color',s.gray,'LineWidth',1,'HandleVisibility','off');
% %     xline(ax,1,':','Color',s.gray,'LineWidth',1,'HandleVisibility','off');
% %     inside=rr(rr>=w(1) & rr<=w(2));
% %     if ~isempty(inside)
% %         plot(ax,inside,zeros(size(inside)),'o','Color',s.blue, ...
% %             'MarkerFaceColor','w','MarkerSize',10,'LineWidth',1.4, ...
% %             'DisplayName','Real roots');
% %     end
% %     % Draw last, with a smaller filled marker, so coincident roots stay visible.
% %     plot(ax,Q,Fpoly(Q),'o','Color',s.orange,'MarkerFaceColor',s.orange, ...
% %         'MarkerSize',5,'DisplayName','Computed root');
% %     xlim(ax,w);
% %     xlabel(ax,'$q$'); ylabel(ax,'$F(q;t)$');
% %     if panel==1
% %         title(ax,'(a) Full polynomial');
% %     else
% %         title(ax,'(b) Root near $q=1$');
% %         text(ax,0.04,0.94,sprintf('$Q=%.8f$',Q),'Units','normalized', ...
% %             'Interpreter','latex','FontSize',12,'VerticalAlignment','top');
% %     end
% %     zec_plot_style(ax);
% %     legend(ax,'Location','southoutside','Orientation','horizontal', ...
% %         'Interpreter','latex','FontSize',12,'Box','off');
% % end
% % sgtitle(layout,sprintf('$t=%.3f$',t),'Interpreter','latex', ...
% %     'FontSize',15,'FontWeight','normal');
% % if saveFigures
% %     zec_export_figure(fig,folder,sprintf('quartic_step_%04d',m));
% % end
% % end
