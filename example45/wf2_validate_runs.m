function c=wf2_validate_runs(runs,expected)
assert(iscell(runs) && numel(runs)==2,'WF2:Results','Exactly two results are required.');
c=runs{1}.config;wf2_validate_config(c);
if nargin>1
 assert(isequal(c,expected),'WF2:ConfigMismatch','Saved results differ from the requested settings.');
end
schemes={'first_order','second_order'};
for j=1:2
 h=runs{j};
 assert(h.complete,'WF2:Incomplete','%s has not completed.',schemes{j});
 assert(strcmp(h.scheme,schemes{j}),'WF2:SchemeOrder','Expected first_order then second_order.');
 assert(isequal(h.config,c),'WF2:ConfigMismatch','Both schemes must use identical settings.');
 assert(isequal(h.time(:),(0:round(c.T/c.dt))'*c.dt),'WF2:Time','Saved time grid mismatch.');
 assert(numel(h.snapshots)==numel(c.times) && all(~cellfun(@isempty,h.snapshots)), ...
  'WF2:Snapshots','Missing curve snapshots.');
 wf2_check_energy(h);
end
end
