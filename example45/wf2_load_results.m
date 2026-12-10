function [runs,c]=wf2_load_results(folder,expected)
% Replot always reads individual MAT files, never an outdated comparison.mat.
schemes={'first_order','second_order'};runs=cell(2,1);
for j=1:2
 file=fullfile(folder,[schemes{j},'.mat']);
 assert(isfile(file),'WF2:MissingResult','Missing %s. Run this scheme first.',file);
 a=load(file,'H');runs{j}=a.H;
end
if nargin>1,c=wf2_validate_runs(runs,expected);else,c=wf2_validate_runs(runs);end
end
