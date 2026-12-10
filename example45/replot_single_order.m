% 只重画选定格式，不重新计算。
clearvars; clc;
scheme='first_order'; % 或 'second_order'
[~,folder]=wf2_experiment_config();
a=load(fullfile(folder,[scheme,'.mat']),'H');
plot_single_order(a.H,folder,'on');
