function H=wf2_run_scheme(c,scheme,folder)
% Checkpointed time marching. Only requested curve snapshots are retained;
% all scalar diagnostics retain every time level (no filtering/smoothing).
wf2_validate_config(c);
assert(ismember(scheme,{'first_order','second_order'}),'WF2:Scheme','Unknown scheme.');
if ~exist(folder,'dir'),mkdir(folder);end
output=fullfile(folder,[scheme,'.mat']);
checkpoint=fullfile(folder,[scheme,'_checkpoint.mat']);
if exist(output,'file')
 a=load(output,'H');
 assert(isequal(a.H.config,c),'WF2:ConfigConflict', ...
  'Existing result has different settings. Choose a new outputTag/folder to preserve it.');
 assert(strcmp(a.H.scheme,scheme),'WF2:Scheme','Saved scheme does not match the filename.');
 if a.H.complete,H=a.H;wf2_check_energy(H);fprintf('Cached: %s / %s\n',c.name,scheme);return;end
end
M=round(c.T/c.dt);n=0;
S=wf2_initial_state(c);
assert(abs(M*c.dt-c.T)<1e-12 && all(abs(round(c.times/c.dt)*c.dt-c.times)<1e-12));

H=struct('config',c,'scheme',scheme,'complete',false,'time',(0:M)'*c.dt, ...
    'energy',nan(M+1,1),'modifiedEnergy',nan(M+1,1),'meshRatio',nan(M+1,1), ...
    'Q',nan(M+1,1),'QIter',nan(M+1,1),'QIterTotal',nan(M+1,1), ...
    'solverResidual',nan(M+1,1), ...
    'minEdge',nan(M+1,1),'snapshotTimes',c.times,'snapshots',{cell(numel(c.times),1)}, ...
    'CPU',0,'initialShift',S.initialShift);
H.snapshots{1}=S.X;
H=diagnostics(H,S,1);
if exist(checkpoint,'file')
 a=load(checkpoint,'H','S','n');
 assert(isequal(a.H.config,c),'WF2:ConfigConflict', ...
  'Existing checkpoint has different settings. Choose a new outputTag/folder.');
 assert(strcmp(a.H.scheme,scheme),'WF2:Scheme','Checkpoint scheme mismatch.');
 H=a.H;S=a.S;n=a.n;
 validateattributes(n,{'numeric'},{'scalar','integer','>=',0,'<=',M});
 % Check old checkpoints as well: a rolled-back state must not resume at n+1.
 d=diagnostic_values(c,S);
 assert(abs(d.energy-H.energy(n+1))<=1e-10*max(1,abs(d.energy)), ...
  'WF2:Checkpoint','Checkpoint state and recorded step are inconsistent.');
 assert(abs(S.Q-H.Q(n+1))<=1e-12,'WF2:Checkpoint','Checkpoint Q mismatch.');
 if isfield(H,'failure'),H=rmfield(H,'failure');end
 fprintf('Resume: %s / %s, t=%g\n',c.name,scheme,n*c.dt);
end
snapSteps=round(c.times/c.dt);twall=tic;lastPrint=tic;
try
 for step=n+1:M
    old=S;trial=S;ticStep=tic;
    it=NaN;itAll=NaN;res=NaN;
    switch scheme
     case 'first_order'
      [trial.X,trial.k,trial.V,trial.kg,trial.Q,it,res]=wf2core.first_order_step_ZEC(c.dt,c.N,old.X,old.k,old.Q,old.U,c.lambda);
      itAll=it;res=res/c.dt;
     case 'second_order'
      if step<=2
       [trial.X,trial.k,trial.V,trial.kg,trial.Q,itAll]=wf2core.richardson_startup_ZEC(c.dt,c.N,old.X,old.k,old.Q,old.U,c.lambda);
       % No single corrector solve in Richardson startup.
      else
       [trial.X,trial.k,trial.V,trial.kg,trial.Q,it,~,~,itPred,res]=wf2core.second_order_step_ZEC(c.dt,c.N,old.Xm2,old.Xm1,old.X,old.k,old.V,old.kg,old.Q,c.lambda);
       itAll=it+itPred;
      end
     otherwise,error('Unknown scheme.');
    end
    elapsed=toc(ticStep);
    assert(all(isfinite([trial.X(:);trial.k;trial.V;trial.kg;trial.Q])),'Nonfinite solution.');
    trial.U=(trial.X-old.X)/c.dt;trial.Xm2=old.Xm1;trial.Xm1=old.X;
    % Validate the entire trial before committing any history or state.
    d=diagnostic_values(c,trial);
    ix=find(snapSteps==step);
    H.energy(step+1)=d.energy;H.meshRatio(step+1)=d.meshRatio;
    H.minEdge(step+1)=d.minEdge;H.modifiedEnergy(step+1)=d.modifiedEnergy;
    H.Q(step+1)=d.Q;H.solverResidual(step+1)=res;
    H.QIter(step+1)=it;H.QIterTotal(step+1)=itAll;
    if ~isempty(ix),H.snapshots{ix}=trial.X;end
    H.CPU=H.CPU+elapsed;S=trial;n=step;
    if mod(step,c.checkpointEvery)==0 || toc(lastPrint)>45
      fprintf('%s / %s: t=%g / %g, E=%.8g, R=%.5g, Q=%.8g, elapsed=%.1fs\n', ...
       c.name,scheme,step*c.dt,c.T,H.energy(step+1),H.meshRatio(step+1),S.Q,toc(twall));
      save(checkpoint,'H','S','n');lastPrint=tic;
    end
 end
catch err
 H.failure=struct('step',n+1,'time',(n+1)*c.dt,'message',err.message);
 % S and n always describe the same last accepted step, even if saving failed.
 try
  save(checkpoint,'H','S','n');
 catch saveErr
  warning('WF2:CheckpointSave','Could not save checkpoint: %s',saveErr.message);
 end
 rethrow(err);
end
assert(all(~cellfun(@isempty,H.snapshots)),'Missing requested snapshot.');
H.complete=true;
wf2_check_energy(H);
H.finalState=S;
dE=diff(H.energy);
dW=diff(H.modifiedEnergy);
H.maxEnergyIncrease=max(dE);
H.maxModifiedIncrease=max(dW);
H.energyIncreaseCount=sum(dE>1e-10*max(1,max(abs(H.energy))));
H.modifiedIncreaseCount=sum(dW>1e-10*max(1,max(abs(H.modifiedEnergy))));
save(output,'H');
tab=table(H.time,H.energy,H.modifiedEnergy,H.meshRatio,H.Q,H.QIter,H.QIterTotal, ...
 H.solverResidual,H.minEdge,'VariableNames', ...
 {'time','energy','modifiedEnergy','meshRatio','Q','QIter','QIterTotal','solverResidual','minEdge'});
writetable(tab,fullfile(folder,[scheme,'.csv']));
fprintf('DONE %s / %s: CPU %.1fs, max dE %.3e, max dW %.3e, max mesh %.4g\n', ...
 c.name,scheme,H.CPU,H.maxEnergyIncrease,H.maxModifiedIncrease,max(H.meshRatio));
end

function H=diagnostics(H,S,i)
d=diagnostic_values(H.config,S);
H.energy(i)=d.energy;H.meshRatio(i)=d.meshRatio;H.minEdge(i)=d.minEdge;
H.Q(i)=d.Q;H.modifiedEnergy(i)=d.modifiedEnergy;
end

function d=diagnostic_values(c,S)
h=wf2core.edge_geometry_ZEC(S.X);
d.energy=wf2core.compete_energy(c.N,S.X,S.k,c.lambda);
d.meshRatio=max(h)/min(h);d.minEdge=min(h);d.Q=S.Q;
d.modifiedEnergy=wf2_modified_energy(d.energy,S.Q);
assert(all(isfinite([d.energy,d.meshRatio,d.minEdge,d.modifiedEnergy])), ...
 'WF2:Diagnostics','Nonfinite diagnostics.');
end
