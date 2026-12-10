function c=wf2_case_config(name)
% Paper parameters, shared by both schemes in each experiment.
c=struct('name',name,'shape','tube','lambda',0,'N',128,'dt',1e-4, ...
    'times',[0,1,2,3,5,10,20,50],...
    'initialization','common_BGN','version',1,'checkpointEvery',5000);
switch name
 case 'tube_lambda0'
 case 'tube_lambda0p5'
    c.lambda=0.5;c.N=256;c.dt=1e-4;c.times=[0,0.2,0.4,1,2,3,4,10];
 case 'tube_lambda2'
    c.lambda=2;c.N=256;c.dt=1e-4;c.times=[0,0.2,0.4,0.6,0.8,1,2,10];
 case 'lemniscate_lambda0'
    % User-approved refinement: original dt=1e-3 loses real first-order roots.
    c.shape='lemniscate';c.N=256;c.dt=1e-5;c.times=[0,0.2,0.4,1,2,3,5,10];
 case 'lemniscate_lambda0p4'
    c.shape='lemniscate';c.lambda=0.4;c.N=256;c.dt=1e-5;c.times=[0,0.2,0.4,1,2,3,5,10];
 otherwise,error('Unknown case: %s',name);
end
c.T=c.times(end);
end
