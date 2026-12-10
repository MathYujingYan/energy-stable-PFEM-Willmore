function s = pccn_plot_style(ax)
% Shared print-friendly palette and typography; no global graphics changes.
s.blue=[0.00 0.35 0.65];
s.orange=[0.85 0.33 0.10];
s.green=[0.00 0.52 0.42];
s.purple=[0.49 0.28 0.63];
s.gray=[0.42 0.45 0.49];
s.light=[0.91 0.94 0.97];
s.colors=[s.blue;s.orange;s.green;s.purple];
s.lines={'-','--','-.',':'};
s.markers={'o','s','^','d'};
if nargin>0
    set(ax,'FontName','Times New Roman','FontSize',12,'FontWeight','normal', ...
        'LineWidth',0.8,'TickDir','out','TickLabelInterpreter','latex', ...
        'Box','on','XGrid','on','YGrid','on','GridAlpha',0.12, ...
        'MinorGridAlpha',0.06,'Layer','top');
    set([ax.XLabel,ax.YLabel],'Interpreter','latex','FontSize',15);
    set(ax.Title,'Interpreter','latex','FontSize',13,'FontWeight','normal');
end
end
