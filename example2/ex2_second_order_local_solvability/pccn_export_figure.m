function pccn_export_figure(fig,folder,name)
% Editable source, vector PDF/EPS, and a 300 dpi preview share one basename.
if ~exist(folder,'dir'), mkdir(folder); end
base=fullfile(folder,name);
set(fig,'Color','w','InvertHardcopy','off');
drawnow;
exportgraphics(fig,[base,'.pdf'],'ContentType','vector','BackgroundColor','white');
exportgraphics(fig,[base,'.eps'],'ContentType','vector','BackgroundColor','white');
exportgraphics(fig,[base,'.png'],'Resolution',300,'BackgroundColor','white');
savefig(fig,[base,'.fig']);
end
