function [c,folder]=wf2_experiment_config()
% 只在这里设置一阶、二阶共用的算例和参数。
% 可选：tube_lambda0、tube_lambda0p5、tube_lambda2、
%       lemniscate_lambda0、lemniscate_lambda0p4。
caseName='tube_lambda0';
c=wf2_case_config(caseName);
% 按需取消注释；输出时刻须从 0 开始且为 dt 的整数倍。
% c.N=128;
% c.dt=1e-3;
% c.times=[0,1,2,3,5];
c.T=c.times(end);
% 改参数时换一个标签，避免覆盖旧结果。
outputTag=caseName;
folder=fullfile(fileparts(mfilename('fullpath')),'results',outputTag);
end
