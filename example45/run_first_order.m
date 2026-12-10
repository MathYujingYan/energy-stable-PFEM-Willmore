% 只计算一阶，完成后自动画一阶自己的图。
clearvars; clc;
[c,folder]=wf2_experiment_config();
H=wf2_run_scheme(c,'first_order',folder);
plot_single_order(H,folder,'on');
