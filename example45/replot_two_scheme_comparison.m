% 一阶、二阶已分别完成时，只读取数据重画，不重新计算。
clearvars; clc;
[c,folder]=wf2_experiment_config();
[runs,c]=wf2_load_results(folder,c);
plot_two_scheme_comparison(runs,folder,'on');
save(fullfile(folder,'comparison.mat'),'runs','c');
