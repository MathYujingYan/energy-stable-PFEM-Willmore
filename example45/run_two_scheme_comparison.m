% 一键计算一阶和二阶并自动生成对比图；没有 Picard 计算。
clearvars; clc;
[c,folder]=wf2_experiment_config();
runs=run_two_scheme_case(c,true,'on',folder);
