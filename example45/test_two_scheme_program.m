function test_two_scheme_program()
% Tests are small and write only to a new temporary directory.
root=tempname;mkdir(root);fprintf('Test output: %s\n',root);
c=wf2_case_config('tube_lambda0');c.N=32;c.dt=1e-4;
c.times=[0,2e-4,4e-4];c.T=c.times(end);c.checkpointEvery=3;
folder=fullfile(root,'normal');
h=wf2_run_scheme(c,'first_order',folder);
assert(~isfile(fullfile(folder,'second_order.mat')));
expect_error(@() wf2_load_results(folder,c),'WF2:MissingResult');
runs=run_two_scheme_case(c,false,'off',folder);
assert(numel(runs)==2 && ~isfile(fullfile(folder,'picard.mat')));
assert(isequaln(h,runs{1}));
for j=1:2
 h=runs{j};
 expected=h.energy+0.5*(h.Q.^2-1);
 assert(isequal(h.modifiedEnergy,expected));
 assert(h.modifiedEnergy(1)==h.energy(1));
 % Independent final physical-energy quadrature on polygon edges.
 X=h.finalState.X;k=h.finalState.k;prev=[size(X,1),1:size(X,1)-1];
 ell=sqrt(sum((X-X(prev,:)).^2,2));
 E=sum(ell.*(k.^2+k(prev).^2))/4+c.lambda*sum(ell);
 assert(abs(h.energy(end)-E)<1e-12);
 tab=readtable(fullfile(folder,[h.scheme,'.csv']));
 assert(max(abs(tab.modifiedEnergy-tab.energy-0.5*(tab.Q.^2-1)))<1e-10);
 resume=fullfile(root,['resume_',h.scheme]);mkdir(resume);
 copyfile(fullfile(folder,[h.scheme,'_checkpoint.mat']),resume);
 resumed=wf2_run_scheme(c,h.scheme,resume);
 assert(isequaln(resumed.finalState,h.finalState));
 assert(isequaln(resumed.energy,h.energy) && isequaln(resumed.modifiedEnergy,h.modifiedEnergy));
end
assert(isequal(wf2_modified_energy([3,3,3],[0,1,2]),[2.5,3,4.5]));
bad=runs;bad{2}.modifiedEnergy(2)=bad{2}.modifiedEnergy(2)+1;
expect_error(@() wf2_validate_runs(bad),'WF2:Energy');
bad=runs;bad{2}.config.dt=2*c.dt;
expect_error(@() wf2_validate_runs(bad),'WF2:ConfigMismatch');
expect_error(@() wf2_run_scheme(c,'picard',root),'WF2:Scheme');
short=c;short.times=[0,c.dt,2*c.dt];short.T=short.times(end);
shortFolder=fullfile(root,'startup');
r=run_two_scheme_case(short,true,'off',shortFolder);
files=dir(fullfile(shortFolder,'*.png'));
assert(sum(~startsWith({files.name},'._'))==7);
assert(all(isnan(r{2}.QIter)));
plot_single_order(r{2},shortFolder,'off');
assert(isfile(fullfile(shortFolder,'single_second_order','modified_energy.png')));
fprintf('PASS: two schemes only, energy identity, CSV, resume, isolation, mismatch guards, startup plots.\n');
end

function expect_error(f,id)
try,f();catch err
 assert(strcmp(err.identifier,id),'Unexpected error: %s (%s)',err.message,err.identifier);return;
end
error('Expected error %s was not raised.',id);
end
