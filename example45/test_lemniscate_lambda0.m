% 本算例的一阶、二阶计算及对比图（不计算 Picard）。
clearvars; clc;
c=wf2_case_config('lemniscate_lambda0');
% c.N=128; c.dt=1e-3;
% c.times=[0,1,2,3,5];
c.T=c.times(end);
% outputTag=c.name; % 修改参数时换一个保存标签。
outputTag='lemniscate_lambda01e5';% 修改参数时换一个保存标签。
folder=fullfile(fileparts(mfilename('fullpath')),'results',outputTag);
runs=run_two_scheme_case(c,true,'on',folder);
