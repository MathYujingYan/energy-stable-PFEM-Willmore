function S=wf2_initial_state(c)
if strcmp(c.shape,'tube'),Y=wf2core.generate_tube(c.N);
else,Y=wf2core.generate_lemniscate_variant(c.N);end
if strcmp(c.initialization,'common_BGN')
 [X,k,deltaX]=wf2core.BGN_initialize_ZEC(Y);
else,error('Unsupported initialization.');end
[U,V]=wf2core.initial_velocity_ZEC(c.N,X,k,c.lambda);
S=struct('X',X,'k',k,'V',V,'kg',k,'Q',1,'U',U, ...
    'Xm1',X,'Xm2',X,'inputCurve',Y,'initialShift',max(vecnorm(deltaX,2,2)));
end
