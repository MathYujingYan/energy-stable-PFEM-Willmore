function figureFolder=plot_single_order(H,folder,visible)
% Plot one completed scheme without loading or computing any other scheme.
% Usage: plot_single_order(H,folder) or plot_single_order(H,folder,'off').
if nargin<3,visible='on';end
assert(H.complete,'WF2:Incomplete','This scheme has not completed.');
c=H.config;wf2_validate_config(c);
wf2_check_energy(H);
schemes={'first_order','second_order'};
names={'First order','Second order'};
colors=[0,0.35,0.65;0.85,0.33,0.10];
j=find(strcmp(H.scheme,schemes),1);
assert(~isempty(j),'WF2:Scheme','Unknown scheme.');
assert(numel(H.snapshots)==numel(c.times) && all(~cellfun(@isempty,H.snapshots)), ...
 'WF2:Snapshots','Missing curve snapshots.');
figureFolder=fullfile(folder,['single_',H.scheme]);
if ~exist(figureFolder,'dir'),mkdir(figureFolder);end
label=sprintf('%s, $\\lambda=%g$, $N=%d$, $\\Delta t=%g$',names{j},c.lambda,c.N,c.dt);

fig=figure('Color','w','Visible',visible,'Position',[100,100,980,650]);
ax=axes(fig);hold(ax,'on');
timeColors=turbo(numel(c.times));
timeColors(1,:)=[0,0.35,0.85];timeColors(end,:)=[0.85,0.1,0.1];
for k=1:numel(c.times)
 X=H.snapshots{k};X=[X;X(1,:)];
 plot(ax,X(:,1),X(:,2),'Color',timeColors(k,:),'LineWidth',1.5, ...
  'DisplayName',sprintf('$t=%g$',c.times(k)));
end
axis(ax,'equal');axis(ax,'padded');xlabel(ax,'$x$');ylabel(ax,'$y$');title(ax,label);
style(ax);
legend(ax,'Location','southoutside','NumColumns',min(4,numel(c.times)), ...
 'Interpreter','latex','Box','off');
export_figure(fig,figureFolder,'evolution',visible);

fields={'energy','modifiedEnergy','meshRatio','Q','QIter'};
labels={'$E_h$','$\widetilde E_h=E_h+\frac{1}{2}(Q^2-1)$', ...
 '$R_h=\max_j\ell_j/\min_j\ell_j$','$Q$','$N_{\mathrm{iter}}^Q$'};
files={'energy','modified_energy','mesh_ratio','Q_values','Q_iterations'};
for k=1:numel(fields)
 fig=figure('Color','w','Visible',visible,'Position',[100,100,880,600]);
 ax=axes(fig);hold(ax,'on');
 field=fields{k};t=H.time(:);y=H.(field);y=y(:);
 assert(numel(t)==numel(y),'WF2:TimeMismatch','Diagnostic length does not match time.');
 ok=isfinite(y);t=t(ok);y=y(ok);
 isIterations=strcmp(field,'QIter');
 if isempty(y)
  text(ax,0.5,0.5,'Startup only: no corrector iterations', ...
   'Units','normalized','HorizontalAlignment','center','FontSize',12);
 elseif isIterations
  ix=unique([1;find(diff(y)~=0)+1;numel(y)]);
  if numel(y)==1
   plot(ax,t,y,'o','Color',colors(j,:),'MarkerFaceColor',colors(j,:));
  else
   stairs(ax,t(ix),y(ix),'Color',colors(j,:),'LineWidth',1.3);
  end
  ylim(ax,[min(y)-0.5,max(y)+0.5]);
  if max(y)-min(y)<=20,yticks(ax,min(y):max(y));end
 else
  plot(ax,t,y,'Color',colors(j,:),'LineWidth',1.7);
 end
 if ismember(field,{'meshRatio','Q'})
  yline(ax,1,':','Color',[0.5,0.5,0.5],'HandleVisibility','off');
 end
 xlim(ax,[0,c.T]);xlabel(ax,'$t$');ylabel(ax,labels{k});title(ax,label);
 if strcmp(H.scheme,'second_order') && strcmp(field,'QIter')
  title(ax,{label,'Corrector iterations (startup excluded)'});
 end
 style(ax);
 export_figure(fig,figureFolder,files{k},visible);
end
fprintf('Single-scheme figures saved in:\n%s\n',figureFolder);
end

function style(ax)
set(ax,'FontName','Times New Roman','FontSize',12,'TickLabelInterpreter','latex', ...
 'LineWidth',0.8,'Box','on','XGrid','on','YGrid','on','GridAlpha',0.12,'TickDir','out');
set([ax.XLabel,ax.YLabel],'Interpreter','latex','FontSize',14);
set(ax.Title,'Interpreter','latex','FontSize',13,'FontWeight','normal');
end

function export_figure(fig,folder,name,visible)
base=fullfile(folder,name);drawnow;
exportgraphics(fig,[base,'.png'],'Resolution',220,'BackgroundColor','white');
exportgraphics(fig,[base,'.pdf'],'ContentType','vector','BackgroundColor','white');
exportgraphics(fig,[base,'.eps'],'ContentType','vector','BackgroundColor','white');
savefig(fig,[base,'.fig']);
if strcmpi(visible,'off'),close(fig);end
end
