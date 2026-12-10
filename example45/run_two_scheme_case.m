function runs=run_two_scheme_case(c,makePlots,visible,folder)
% Compute/reuse two schemes with the same configuration, then compare.
if nargin<2,makePlots=true;end
if nargin<3,visible='on';end
if nargin<4,folder=fullfile(fileparts(mfilename('fullpath')),'results',c.name);end
wf2_validate_config(c);
schemes={'first_order','second_order'};
runs=cell(2,1);
for j=1:2
    runs{j}=wf2_run_scheme(c,schemes{j},folder);
end
wf2_validate_runs(runs,c);
save(fullfile(folder,'comparison.mat'),'runs','c');
if makePlots
    plot_two_scheme_comparison(runs,folder,visible);
end
end
