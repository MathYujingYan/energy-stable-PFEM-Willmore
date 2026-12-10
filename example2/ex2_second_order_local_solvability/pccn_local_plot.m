function fig=pccn_local_plot(F,Q,rr,m,t,fullWindow,zoomWindow,saveFigures,folder,autoZoom)
if nargin<10, autoZoom=true; end
s=pccn_plot_style();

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
        w=pccn_zoom_window(Q,0,zoomWindow);
    else
        w=zoomWindow;
    end
    q=sort(unique([linspace(w(1),w(2),1600),1,Q]));
    hp=plot(ax,q,F(q),'Color',s.blue,'LineWidth',2.2,'DisplayName','F(q;t)');
    yline(ax,0,'--','Color',s.gray,'LineWidth',1.2,'HandleVisibility','off');
    xline(ax,1,':','Color',s.gray,'LineWidth',1.2,'HandleVisibility','off');
    inside=rr(rr>=w(1) & rr<=w(2)); hr=[];
    if ~isempty(inside)
        hr=plot(ax,inside,zeros(size(inside)),'o','Color',s.blue,'MarkerFaceColor','w','MarkerSize',10,'LineWidth',1.5,'DisplayName','Located roots');
    end
    hc=plot(ax,Q,F(Q),'o','Color',s.orange,'MarkerFaceColor',s.orange,'MarkerSize',6,'DisplayName','Computed root');
    if panel==1, h1=hp; h2=hr; h3=hc; end
    xlim(ax,w);
    if panel==1
        title(ax,'(a) Nonlinear auxiliary equation','Interpreter','tex','FontSize',15,'FontWeight','bold');
    else
        title(ax,'(b) Root near q=1','Interpreter','tex','FontSize',15,'FontWeight','bold');
        text(ax,0.04,0.94,sprintf('Q=%.8f',Q),'Units','normalized','Interpreter','tex','FontSize',13,'FontWeight','bold','VerticalAlignment','top');
    end
    pccn_plot_style(ax);
    set(ax,'FontSize',14,'FontWeight','bold','LineWidth',1.5,'XScale','linear','YScale','linear');
    xlabel(ax,'q','Interpreter','tex','FontSize',14,'FontWeight','bold');
    ylabel(ax,'F(q;t)','Interpreter','tex','FontSize',14,'FontWeight','bold');
end

if ~isempty(h2)
    legendHandles=[h1,h2,h3]; legendLabels={'F(q;t)','Located roots','Computed root'};
else
    legendHandles=[h1,h3]; legendLabels={'F(q;t)','Computed root'};
end
lgd=legend(legendHandles,legendLabels,'Interpreter','tex','FontSize',12,'FontWeight','bold','Orientation','horizontal','Box','off');
lgd.Layout.Tile='south';

sgtitle(layout,sprintf('t=%.3f',t),'Interpreter','tex','FontSize',15,'FontWeight','bold');

if saveFigures
    pccn_export_figure(fig,folder,sprintf('PC_CN_step_%04d',m));
end
end

% function fig=pccn_local_plot(F,Q,rr,m,t,fullWindow,zoomWindow,saveFigures,folder,autoZoom)
% % Second-order nonlinear residual, located roots and the root near q=1.
% if nargin<10, autoZoom=true; end
% s=pccn_plot_style();
% fig=figure('Color','w','Position',[100,100,1160,450]);
% layout=tiledlayout(fig,1,2,'TileSpacing','compact','Padding','compact');
% for panel=1:2
%     ax=nexttile(layout); hold(ax,'on');
%     if panel==1
%         allx=[rr(:);Q;1;fullWindow(:)];
%         margin=0.06*max(max(allx)-min(allx),1);
%         w=[min(allx)-margin,max(allx)+margin];
%     elseif autoZoom
%         w=pccn_zoom_window(Q,0,zoomWindow);
%     else
%         w=zoomWindow;
%     end
%     q=sort(unique([linspace(w(1),w(2),1600),1,Q]));
%     plot(ax,q,F(q),'Color',s.blue,'LineWidth',2,'DisplayName','$F(q;t)$');
%     yline(ax,0,'--','Color',s.gray,'LineWidth',1,'HandleVisibility','off');
%     xline(ax,1,':','Color',s.gray,'LineWidth',1,'HandleVisibility','off');
%     inside=rr(rr>=w(1) & rr<=w(2));
%     if ~isempty(inside)
%         plot(ax,inside,zeros(size(inside)),'o','Color',s.blue, ...
%             'MarkerFaceColor','w','MarkerSize',10,'LineWidth',1.4, ...
%             'DisplayName','Located roots');
%     end
%     % Draw last, with a smaller filled marker, so coincident roots stay visible.
%     plot(ax,Q,F(Q),'o','Color',s.orange,'MarkerFaceColor',s.orange, ...
%         'MarkerSize',5,'DisplayName','Computed root');
%     xlim(ax,w);
%     xlabel(ax,'$q$'); ylabel(ax,'$F(q;t)$');
%     if panel==1
%         title(ax,'(a) Nonlinear auxiliary equation');
%     else
%         title(ax,'(b) Root near $q=1$');
%         text(ax,0.04,0.94,sprintf('$Q=%.8f$',Q),'Units','normalized', ...
%             'Interpreter','latex','FontSize',12,'VerticalAlignment','top');
%     end
%     pccn_plot_style(ax);
%     legend(ax,'Location','southoutside','Orientation','horizontal', ...
%         'Interpreter','latex','FontSize',10,'Box','off');
% end
% sgtitle(layout,sprintf('$t=%.3f$',t),'Interpreter','latex', ...
%     'FontSize',15,'FontWeight','normal');
% if saveFigures
%     pccn_export_figure(fig,folder,sprintf('PC_CN_step_%04d',m));
% end
% end
