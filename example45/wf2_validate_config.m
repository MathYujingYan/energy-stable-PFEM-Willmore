function wf2_validate_config(c)
% Reject invalid times before creating files or advancing a single step.
validateattributes(c.N,{'numeric'},{'scalar','finite','integer','>=',3});
validateattributes(c.dt,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(c.T,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(c.lambda,{'numeric'},{'scalar','real','finite'});
validateattributes(c.checkpointEvery,{'numeric'},{'scalar','finite','integer','positive'});
validateattributes(c.times,{'numeric'},{'vector','real','finite','nonnegative'});
t=c.times(:);step=t/c.dt;
assert(numel(t)>=2 && t(1)==0 && all(diff(t)>0) && t(end)==c.T, ...
 'WF2:Times','times must start at 0, increase strictly, and end at T.');
assert(all(abs(step-round(step))<=1e-8) && all(diff(round(step))>0), ...
 'WF2:Times','Each output time must be a distinct integer multiple of dt.');
end
