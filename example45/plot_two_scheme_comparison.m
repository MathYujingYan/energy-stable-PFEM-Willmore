function plot_two_scheme_comparison(runs,folder,visible,showTitle)
% Only first-order and second-order results are required.
% Paper version:
%   * ALL figures are exported with exactly the same size (exportSize, in cm),
%     without automatic cropping, so panels of one LaTeX row have equal height;
%   * darker colors, thicker lines, larger fonts (about 8 pt after scaling to
%     0.30--0.32\linewidth in the manuscript);
%   * the on-screen windows keep their original pixel size.
if nargin<3,visible='on';end
if nargin<4,showTitle=false;end          % parameters are given in the captions
c=wf2_validate_runs(runs);
if ~exist(folder,'dir'),mkdir(folder);end

% ---------------- global appearance (paper) ----------------
exportSize = [8 6];  % cm, SAME for every exported figure  (width, height)
LW_main  = 2.6;      % main curves
LW_evol  = 2.0;      % curve snapshots
LW_end   = 2.8;      % initial / final snapshot
LW_inset = 2.0;      % curves in insets
LW_axes  = 1.1;      % axes frame
FS_axes  = 15;       % tick labels
FS_label = 17;       % axis labels
FS_leg   = 13;       % legend
FS_legE  = 11;       % legend of evolution plots (8 entries)
FS_inset = 12;       % inset ticks
winE = [100,100,980,650];  % on-screen windows (pixels), as in the original
winC = [100,100,880,600];
winI = [100,100,900,680];

names={'First order','Second order'};
colors=[0.00,0.12,0.50;      % very dark blue
        0.72,0.02,0.02];     % very dark red
styles={'-','--'};
allXY=vertcat(runs{1}.snapshots{:},runs{2}.snapshots{:});
limits=[min(allXY);max(allXY)];pad=0.07*max(limits(2,:)-limits(1,:),0.1);
timeColors=dark_palette(numel(c.times));
parameterLabel=sprintf('$\\lambda=%g$, $N=%d$, $\\Delta t=%s$',c.lambda,c.N,latex_num(c.dt));

% ---------------- curve evolution ----------------
for j=1:2
 fig=new_figure(visible,winE);
 ax=axes(fig,'Tag','main');hold(ax,'on');
 nt=numel(c.times);
 for k=1:nt
  X=runs{j}.snapshots{k};X=[X;X(1,:)];
  lw=LW_evol; if k==1 || k==nt, lw=LW_end; end
  plot(ax,X(:,1),X(:,2),'Color',timeColors(k,:),'LineWidth',lw, ...
   'DisplayName',sprintf('$t=%g$',c.times(k)));
 end
 axis(ax,'equal');xlim(ax,limits(:,1)'+[-pad(1),pad(1)]);ylim(ax,limits(:,2)'+[-pad(2),pad(2)]);
 xlabel(ax,'$x$');ylabel(ax,'$y$');
 if showTitle,title(ax,[names{j},', ',parameterLabel]);end
 style(ax,LW_axes,FS_axes,FS_label);
 lg=legend(ax,'Location','southoutside','NumColumns',min(4,nt), ...
  'Interpreter','latex','Box','off');
 lg.FontSize=FS_legE; lg.ItemTokenSize=[16,12];
 export_figure(fig,folder,['evolution_',runs{j}.scheme],visible,exportSize);
end

% ---------------- energy, mesh ratio, Q ----------------
fields={'energy','modifiedEnergy','meshRatio','Q'};
ylabels={'$W^m$','$\mathcal{E}^m$','$R_h^m$','$Q^m$'};
%ylabels={'$E_h$','$W_h$','$R_h$','$Q$'};
files={'energy_comparison','modified_energy_comparison','mesh_ratio_comparison','Q_values_comparison'};

for k=1:numel(fields)
 fig=new_figure(visible,winC);
 ax=axes(fig,'Tag','main');hold(ax,'on');
 for j=1:2
  plot(ax,runs{j}.time,runs{j}.(fields{k}),'LineStyle',styles{j}, ...
   'Color',colors(j,:),'LineWidth',LW_main,'DisplayName',names{j});
 end
 xlim(ax,[0,c.T]);xlabel(ax,'$t$');ylabel(ax,ylabels{k});
 if showTitle,title(ax,parameterLabel);end
 style(ax,LW_axes,FS_axes,FS_label);
 lg=legend(ax,'Location','northeast','Box','on','Interpreter','latex');
 lg.FontSize=FS_leg; lg.LineWidth=0.8; lg.ItemTokenSize=[24,12];
 if k>=3,yline(ax,1,':','Color',[0.25,0.25,0.25],'LineWidth',1.4,'HandleVisibility','off');end

 % Local views (same windows as before), drawn bold as well.
 if ~strcmp(fields{k},'meshRatio')
  if k<=2,win=[0.8*c.T,c.T];pos=[0.50,0.40,0.38,0.28];
  else,win=[0,min(2,c.T)];pos=[0.50,0.30,0.38,0.28];end
  ia=axes(fig,'Position',pos,'Tag','inset');hold(ia,'on');yv=cell(2,1);
  for j=1:2
   t=runs{j}.time;y=runs{j}.(fields{k});inside=t>=win(1) & t<=win(2);
   lo=find(t<=win(1),1,'last');hi=find(t>=win(2),1,'first');ix=lo:hi;
   plot(ia,t(ix),y(ix),'LineStyle',styles{j},'Color',colors(j,:),'LineWidth',LW_inset);
   yv{j}=[y(inside);interp1(t,y,win(:),'linear')];
  end
  yv=vertcat(yv{:});span=max(yv)-min(yv);p=max(span*0.08,max(1,max(abs(yv)))*1e-7);
  xlim(ia,win);ylim(ia,[min(yv)-p,max(yv)+p]);
  style(ia,1.0,FS_inset,FS_inset);
  ia.XAxis.Exponent=0; ia.YAxis.TickLabelFormat='%g';
  set(ia,'XTick',linspace(win(1),win(2),3));           % fewer ticks -> readable
  yt=linspace(min(yv)-p,max(yv)+p,4); set(ia,'YTick',yt(2:3));
 end
 export_figure(fig,folder,files{k},visible,exportSize);
end

% ---------------- scalar iterations: one panel, both schemes ----------------
fig=new_figure(visible,winI);
ax=axes(fig,'Tag','main');hold(ax,'on');
yall=[runs{1}.QIter;runs{2}.QIter];yall=yall(isfinite(yall));
if isempty(yall),yl=[-0.5,0.5];else,yl=[min(yall)-0.5,max(yall)+0.5];end
for j=1:2
 t=runs{j}.time;y=runs{j}.QIter;ok=isfinite(y);t=t(ok);y=y(ok);
 if isempty(y), continue; end
 if isscalar(y)
  plot(ax,t,y,'o','Color',colors(j,:),'MarkerFaceColor',colors(j,:), ...
   'MarkerSize',7,'DisplayName',names{j});
 else
  ix=unique([1;find(diff(y)~=0)+1;numel(y)]);
  stairs(ax,t(ix),y(ix),'LineStyle',styles{j},'Color',colors(j,:), ...
   'LineWidth',LW_main,'DisplayName',names{j});
 end
end
xlim(ax,[0,c.T]);ylim(ax,yl);xlabel(ax,'$t$');ylabel(ax,'Iterations');
if ~isempty(yall) && max(yall)-min(yall)<=20,yticks(ax,min(yall):max(yall));end
if showTitle,title(ax,parameterLabel);end
style(ax,LW_axes,FS_axes,FS_label);
lg=legend(ax,'Location','northeast','Box','on','Interpreter','latex');
lg.FontSize=FS_leg; lg.ItemTokenSize=[24,12];
export_figure(fig,folder,'Q_iterations_comparison',visible,exportSize);
fprintf('Two-scheme comparison figures saved in:\n%s\n',folder);
end

% =====================================================================
function fig=new_figure(visible,winPos)
% On-screen window keeps the original pixel size.
fig=figure('Color','w','Visible',visible,'Units','pixels','Position',winPos);
end

function C=dark_palette(n)
% Dark, print-friendly colors (no yellow/cyan); blue -> ... -> red.
anchors=[0.00 0.10 0.55;   % very dark blue
         0.00 0.35 0.45;   % dark teal
         0.05 0.40 0.05;   % dark green
         0.60 0.32 0.00;   % dark orange/brown
         0.45 0.05 0.45;   % dark purple
         0.70 0.02 0.02];  % very dark red
if n==1, C=anchors(1,:); return; end
s=linspace(0,1,size(anchors,1)); q=linspace(0,1,n);
C=interp1(s,anchors,q);
end

function s=latex_num(x)
% 1e-05 -> 10^{-5}
e=floor(log10(x)); m=x/10^e;
if abs(m-1)<1e-12, s=sprintf('10^{%d}',e); else, s=sprintf('%g\\times10^{%d}',m,e); end
end

function style(ax,lwAxes,fsAxes,fsLabel)
set(ax,'FontName','Times New Roman','FontSize',fsAxes,'TickLabelInterpreter','latex', ...
 'LineWidth',lwAxes,'Box','on','XGrid','on','YGrid','on','GridAlpha',0.15, ...
 'TickDir','out','TickLength',[0.015,0.015],'Layer','top', ...
 'XColor',[0 0 0],'YColor',[0 0 0]);
set([ax.XLabel,ax.YLabel],'Interpreter','latex','FontSize',fsLabel);
set(ax.Title,'Interpreter','latex','FontSize',fsLabel-2,'FontWeight','normal');
end

function export_figure(fig,folder,name,visible,sz)
% Export with EXACTLY sz(1) x sz(2) cm (no automatic cropping), so that all
% exported figures have identical size; then restore the on-screen window.
base=fullfile(folder,name);
oldUnits=fig.Units; oldPos=fig.Position;
set(fig,'Units','centimeters','Position',[2 2 sz], ...
 'PaperUnits','centimeters','PaperSize',sz, ...
 'PaperPosition',[0 0 sz],'PaperPositionMode','manual','InvertHardcopy','off');
% let the main axes (with labels and legend) fill the whole figure
mainAx=findall(fig,'Type','axes','Tag','main');
set(mainAx,'PositionConstraint','outerposition','OuterPosition',[0 0 1 1]);
drawnow;
try
 print(fig,[base,'.eps'],'-depsc','-vector');
 print(fig,[base,'.pdf'],'-dpdf','-vector');
catch                                   % MATLAB older than R2021b
 print(fig,[base,'.eps'],'-depsc','-painters');
 print(fig,[base,'.pdf'],'-dpdf','-painters');
end
print(fig,[base,'.png'],'-dpng','-r300');
fig.Units=oldUnits; fig.Position=oldPos; drawnow;   % back to original window size
savefig(fig,[base,'.fig']);
if strcmpi(visible,'off'),close(fig);end
end

% function plot_two_scheme_comparison(runs,folder,visible,showTitle)
% % Only first-order and second-order results are required.
% % Paper version: thicker lines, darker colors, larger fonts, and figures
% % drawn at (about twice) their printed size so that they stay bold after
% % being scaled to 0.30--0.32\linewidth in the manuscript.
% if nargin<3,visible='on';end
% if nargin<4,showTitle=false;end          % parameters are given in the captions
% c=wf2_validate_runs(runs);
% if ~exist(folder,'dir'),mkdir(folder);end
% 
% % ---------------- global appearance (paper) ----------------
% LW_main  = 2.6;    % main curves
% LW_evol  = 2.2;    % curve snapshots
% LW_end   = 3.0;    % initial / final snapshot
% LW_inset = 2.2;    % curves in insets
% LW_axes  = 1.2;    % axes frame
% FS_axes  = 17;     % tick labels
% FS_label = 20;     % axis labels
% FS_leg   = 15;     % legend
% FS_inset = 14;     % inset ticks
% figSize  = [0 0 12 9];     % cm, EXPORT size of comparison plots
% figSizeE = [0 0 14 8.5];   % cm, EXPORT size of evolution plots
% winE = [100,100,980,650];  % on-screen window (pixels), as in the original
% winC = [100,100,880,600];
% winI = [100,100,900,680];
% 
% names={'First order','Second order'};
% colors=[0.00,0.20,0.62;      % dark blue
%         0.80,0.10,0.05];     % dark red
% styles={'-','--'};
% allXY=vertcat(runs{1}.snapshots{:},runs{2}.snapshots{:});
% limits=[min(allXY);max(allXY)];pad=0.07*max(limits(2,:)-limits(1,:),0.1);
% timeColors=dark_palette(numel(c.times));
% parameterLabel=sprintf('$\\lambda=%g$, $N=%d$, $\\Delta t=%s$',c.lambda,c.N,latex_num(c.dt));
% 
% % ---------------- curve evolution ----------------
% for j=1:2
%  fig=new_figure(visible,winE);
%  ax=axes(fig);hold(ax,'on');
%  nt=numel(c.times);
%  for k=1:nt
%   X=runs{j}.snapshots{k};X=[X;X(1,:)];
%   lw=LW_evol; if k==1 || k==nt, lw=LW_end; end
%   plot(ax,X(:,1),X(:,2),'Color',timeColors(k,:),'LineWidth',lw, ...
%    'DisplayName',sprintf('$t=%g$',c.times(k)));
%  end
%  axis(ax,'equal');xlim(ax,limits(:,1)'+[-pad(1),pad(1)]);ylim(ax,limits(:,2)'+[-pad(2),pad(2)]);
%  xlabel(ax,'$x$');ylabel(ax,'$y$');
%  if showTitle,title(ax,[names{j},', ',parameterLabel]);end
%  style(ax,LW_axes,FS_axes,FS_label);
%  lg=legend(ax,'Location','southoutside','NumColumns',min(4,nt), ...
%   'Interpreter','latex','Box','off');
%  lg.FontSize=FS_leg; lg.ItemTokenSize=[22,18];
%  export_figure(fig,folder,['evolution_',runs{j}.scheme],visible,figSizeE);
% end
% 
% % ---------------- energy, mesh ratio, Q ----------------
% fields={'energy','modifiedEnergy','meshRatio','Q'};
% ylabels={'$E_h$','$W_h$','$R_h$','$Q$'};
% files={'energy_comparison','modified_energy_comparison','mesh_ratio_comparison','Q_values_comparison'};
% 
% for k=1:numel(fields)
%  fig=new_figure(visible,winC);
%  ax=axes(fig);hold(ax,'on');
%  for j=1:2
%   plot(ax,runs{j}.time,runs{j}.(fields{k}),'LineStyle',styles{j}, ...
%    'Color',colors(j,:),'LineWidth',LW_main,'DisplayName',names{j});
%  end
%  xlim(ax,[0,c.T]);xlabel(ax,'$t$');ylabel(ax,ylabels{k});
%  if showTitle,title(ax,parameterLabel);end
%  style(ax,LW_axes,FS_axes,FS_label);
%  lg=legend(ax,'Location','northeast','Box','on','Interpreter','latex');
%  lg.FontSize=FS_leg; lg.LineWidth=0.8; lg.ItemTokenSize=[30,18];
%  if k>=3,yline(ax,1,':','Color',[0.35,0.35,0.35],'LineWidth',1.4,'HandleVisibility','off');end
% 
%  % Local views (same windows as before), drawn bold as well.
%  if ~strcmp(fields{k},'meshRatio')
%   if k<=2,win=[0.8*c.T,c.T];pos=[0.50,0.40,0.38,0.30];
%   else,win=[0,min(2,c.T)];pos=[0.50,0.28,0.38,0.30];end
%   ia=axes(fig,'Position',pos);hold(ia,'on');yv=cell(2,1);
%   for j=1:2
%    t=runs{j}.time;y=runs{j}.(fields{k});inside=t>=win(1) & t<=win(2);
%    lo=find(t<=win(1),1,'last');hi=find(t>=win(2),1,'first');ix=lo:hi;
%    plot(ia,t(ix),y(ix),'LineStyle',styles{j},'Color',colors(j,:),'LineWidth',LW_inset);
%    yv{j}=[y(inside);interp1(t,y,win(:),'linear')];
%   end
%   yv=vertcat(yv{:});span=max(yv)-min(yv);p=max(span*0.08,max(1,max(abs(yv)))*1e-7);
%   xlim(ia,win);ylim(ia,[min(yv)-p,max(yv)+p]);
%   style(ia,1.0,FS_inset,FS_inset);
%   ia.XAxis.Exponent=0; ia.YAxis.TickLabelFormat='%g';
%   set(ia,'XTick',linspace(win(1),win(2),3));           % fewer ticks -> readable
%   yt=linspace(min(yv)-p,max(yv)+p,4); set(ia,'YTick',yt(2:3));
%  end
%  export_figure(fig,folder,files{k},visible,figSize);
% end
% 
% % ---------------- scalar iterations: one panel, both schemes ----------------
% fig=new_figure(visible,winI);
% ax=axes(fig);hold(ax,'on');
% yall=[runs{1}.QIter;runs{2}.QIter];yall=yall(isfinite(yall));
% if isempty(yall),yl=[-0.5,0.5];else,yl=[min(yall)-0.5,max(yall)+0.5];end
% for j=1:2
%  t=runs{j}.time;y=runs{j}.QIter;ok=isfinite(y);t=t(ok);y=y(ok);
%  if isempty(y), continue; end
%  if isscalar(y)
%   plot(ax,t,y,'o','Color',colors(j,:),'MarkerFaceColor',colors(j,:), ...
%    'MarkerSize',7,'DisplayName',names{j});
%  else
%   ix=unique([1;find(diff(y)~=0)+1;numel(y)]);
%   stairs(ax,t(ix),y(ix),'LineStyle',styles{j},'Color',colors(j,:), ...
%    'LineWidth',LW_main,'DisplayName',names{j});
%  end
% end
% xlim(ax,[0,c.T]);ylim(ax,yl);xlabel(ax,'$t$');ylabel(ax,'Iterations');
% if ~isempty(yall) && max(yall)-min(yall)<=20,yticks(ax,min(yall):max(yall));end
% if showTitle,title(ax,parameterLabel);end
% style(ax,LW_axes,FS_axes,FS_label);
% lg=legend(ax,'Location','northeast','Box','on','Interpreter','latex');
% lg.FontSize=FS_leg; lg.ItemTokenSize=[30,18];
% export_figure(fig,folder,'Q_iterations_comparison',visible,figSize);
% fprintf('Two-scheme comparison figures saved in:\n%s\n',folder);
% end
% 
% % =====================================================================
% function fig=new_figure(visible,winPos)
% % On-screen window keeps the original pixel size.
% fig=figure('Color','w','Visible',visible,'Units','pixels','Position',winPos);
% end
% 
% function C=dark_palette(n)
% % Dark, print-friendly colors (no yellow/cyan); blue -> ... -> red.
% anchors=[0.00 0.20 0.70;   % dark blue
%          0.00 0.45 0.55;   % dark teal
%          0.10 0.50 0.10;   % dark green
%          0.75 0.45 0.00;   % dark orange
%          0.55 0.10 0.55;   % purple
%          0.80 0.08 0.08];  % dark red
% if n==1, C=anchors(1,:); return; end
% s=linspace(0,1,size(anchors,1)); q=linspace(0,1,n);
% C=interp1(s,anchors,q);
% end
% 
% function s=latex_num(x)
% % 1e-05 -> 10^{-5}
% e=floor(log10(x)); m=x/10^e;
% if abs(m-1)<1e-12, s=sprintf('10^{%d}',e); else, s=sprintf('%g\\times10^{%d}',m,e); end
% end
% 
% function style(ax,lwAxes,fsAxes,fsLabel)
% set(ax,'FontName','Times New Roman','FontSize',fsAxes,'TickLabelInterpreter','latex', ...
%  'LineWidth',lwAxes,'Box','on','XGrid','on','YGrid','on','GridAlpha',0.15, ...
%  'TickDir','out','TickLength',[0.015,0.015],'Layer','top');
% set([ax.XLabel,ax.YLabel],'Interpreter','latex','FontSize',fsLabel);
% set(ax.Title,'Interpreter','latex','FontSize',fsLabel-2,'FontWeight','normal');
% end
% 
% function export_figure(fig,folder,name,visible,printSize)
% % Temporarily shrink the figure to its printed size (cm) so that line widths
% % and fonts are exported bold, then restore the on-screen window.
% base=fullfile(folder,name);
% oldUnits=fig.Units; oldPos=fig.Position;
% fig.Units='centimeters'; fig.Position=[2 2 printSize(3:4)]; drawnow;
% exportgraphics(fig,[base,'.png'],'Resolution',300,'BackgroundColor','white');
% exportgraphics(fig,[base,'.pdf'],'ContentType','vector','BackgroundColor','white');
% exportgraphics(fig,[base,'.eps'],'ContentType','vector','BackgroundColor','white');
% fig.Units=oldUnits; fig.Position=oldPos; drawnow;   % back to original window size
% savefig(fig,[base,'.fig']);
% if strcmpi(visible,'off'),close(fig);end
% end
% 
% 
% % function plot_two_scheme_comparison(runs,folder,visible)
% % % Only first-order and second-order results are required.
% % if nargin<3,visible='on';end
% % c=wf2_validate_runs(runs);
% % if ~exist(folder,'dir'),mkdir(folder);end
% % names={'First order','Second order'};
% % colors=[0,0.35,0.65;0.85,0.33,0.10];styles={'-','--'};
% % allXY=vertcat(runs{1}.snapshots{:},runs{2}.snapshots{:});
% % limits=[min(allXY);max(allXY)];pad=0.07*max(limits(2,:)-limits(1,:),0.1);
% % timeColors=turbo(numel(c.times));timeColors(1,:)=[0,0.35,0.85];timeColors(end,:)=[0.85,0.1,0.1];
% % parameterLabel=sprintf('$\\lambda=%g$, $N=%d$, $\\Delta t=%g$',c.lambda,c.N,c.dt);
% % for j=1:2
% %  fig=figure('Color','w','Visible',visible,'Position',[100,100,980,650]);
% %  ax=axes(fig);hold(ax,'on');
% %  for k=1:numel(c.times)
% %   X=runs{j}.snapshots{k};X=[X;X(1,:)];
% %   plot(ax,X(:,1),X(:,2),'Color',timeColors(k,:),'LineWidth',1.5, ...
% %    'DisplayName',sprintf('$t=%g$',c.times(k)));
% %  end
% %  axis(ax,'equal');xlim(ax,limits(:,1)'+[-pad(1),pad(1)]);ylim(ax,limits(:,2)'+[-pad(2),pad(2)]);
% %  xlabel(ax,'$x$');ylabel(ax,'$y$');title(ax,[names{j},', ',parameterLabel]);
% %  style(ax);legend(ax,'Location','southoutside','NumColumns',min(4,numel(c.times)), ...
% %   'Interpreter','latex','Box','off');
% %  export_figure(fig,folder,['evolution_',runs{j}.scheme],visible);
% % end
% % 
% % fields={'energy','modifiedEnergy','meshRatio','Q'};
% % ylabels={'$E_h$','$W_h$', ...
% %  '$R_h=\max_j\ell_j/\min_j\ell_j$','$Q$'};
% % files={'energy_comparison','modified_energy_comparison','mesh_ratio_comparison','Q_values_comparison'};
% % 
% % for k=1:numel(fields)
% %  fig=figure('Color','w','Visible',visible,'Position',[100,100,880,600]);
% %  ax=axes(fig);hold(ax,'on');
% % 
% %  for j=1:2
% %   plot(ax,runs{j}.time,runs{j}.(fields{k}),'LineStyle',styles{j}, ...
% %    'Color',colors(j,:),'LineWidth',1.7,'DisplayName',names{j});
% %  end
% % 
% %  xlim(ax,[0,c.T]);xlabel(ax,'$t$');ylabel(ax,ylabels{k});title(ax,parameterLabel);
% %  style(ax);legend(ax,'Location','northeast','Box','on','Interpreter','latex');
% %  if k>=3,yline(ax,1,':','Color',[0.5,0.5,0.5],'HandleVisibility','off');end
% %  % Same local views as the reference program, using unfiltered data.
% % 
% %  if ~strcmp(fields{k},'meshRatio')
% %  if k<=2,win=[0.8*c.T,c.T];pos=[0.53,0.39,0.33,0.28];
% %  else,win=[0,min(2,c.T)];pos=[0.53,0.27,0.33,0.28];end
% %  ia=axes(fig,'Position',pos);hold(ia,'on');yv=cell(2,1);
% %  for j=1:2
% %   t=runs{j}.time;y=runs{j}.(fields{k});inside=t>=win(1) & t<=win(2);
% %   % Include neighboring samples so short runs still show the line segment.
% %   lo=find(t<=win(1),1,'last');hi=find(t>=win(2),1,'first');ix=lo:hi;
% %   plot(ia,t(ix),y(ix),'LineStyle',styles{j},'Color',colors(j,:),'LineWidth',1.2);
% %   yv{j}=[y(inside);interp1(t,y,win(:),'linear')];
% %  end
% %  yv=vertcat(yv{:});span=max(yv)-min(yv);p=max(span*0.08,max(1,max(abs(yv)))*1e-7);
% %  xlim(ia,win);ylim(ia,[min(yv)-p,max(yv)+p]);xlabel(ia,'$t$');style(ia);set(ia,'FontSize',10);
% %  end
% %  export_figure(fig,folder,files{k},visible);
% % end
% % 
% % 
% % fig=figure('Color','w','Visible',visible,'Position',[100,100,900,680]);
% % layout=tiledlayout(fig,2,1,'TileSpacing','compact','Padding','compact');
% % yall=[runs{1}.QIter;runs{2}.QIter];yall=yall(isfinite(yall));
% % if isempty(yall),yl=[-0.5,0.5];else,yl=[min(yall)-0.5,max(yall)+0.5];end
% % for j=1:2
% %  ax=nexttile(layout);t=runs{j}.time;y=runs{j}.QIter;
% %  ok=isfinite(y);t=t(ok);y=y(ok);
% %  if isempty(y)
% %   text(ax,0.5,0.5,'Startup only: no corrector iterations','Units','normalized', ...
% %    'HorizontalAlignment','center','FontSize',11);
% %  elseif isscalar(y)
% %   plot(ax,t,y,'o','Color',colors(j,:),'MarkerFaceColor',colors(j,:));
% %  else
% %   ix=unique([1;find(diff(y)~=0)+1;numel(y)]);
% %   stairs(ax,t(ix),y(ix),'Color',colors(j,:),'LineWidth',1.2);
% %  end
% %  xlim(ax,[0,c.T]);ylim(ax,yl);xlabel(ax,'$t$');ylabel(ax,'$N_{\mathrm{iter}}^Q$');
% %  if ~isempty(yall) && max(yall)-min(yall)<=20,yticks(ax,min(yall):max(yall));end
% %  if j==1,title(ax,'(a) First-order scalar solve');
% %  else,title(ax,'(b) Second-order scalar solve');end
% %  style(ax);
% % end
% % sgtitle(layout,parameterLabel,'Interpreter','latex');
% % export_figure(fig,folder,'Q_iterations_comparison',visible);
% % fprintf('Two-scheme comparison figures saved in:\n%s\n',folder);
% % end
% % 
% % function style(ax)
% % set(ax,'FontName','Times New Roman','FontSize',12,'TickLabelInterpreter','latex', ...
% %  'LineWidth',0.8,'Box','on','XGrid','on','YGrid','on','GridAlpha',0.12,'TickDir','out');
% % set([ax.XLabel,ax.YLabel],'Interpreter','latex','FontSize',14);
% % set(ax.Title,'Interpreter','latex','FontSize',13,'FontWeight','normal');
% % end
% % 
% % function export_figure(fig,folder,name,visible)
% % base=fullfile(folder,name);drawnow;
% % exportgraphics(fig,[base,'.png'],'Resolution',220,'BackgroundColor','white');
% % exportgraphics(fig,[base,'.pdf'],'ContentType','vector','BackgroundColor','white');
% % exportgraphics(fig,[base,'.eps'],'ContentType','vector','BackgroundColor','white');
% % savefig(fig,[base,'.fig']);
% % if strcmpi(visible,'off'),close(fig);end
% % end
