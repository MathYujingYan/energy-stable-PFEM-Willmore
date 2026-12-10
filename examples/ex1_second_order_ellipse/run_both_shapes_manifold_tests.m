% Convenience driver: runs the Cauchy test for ellipse and 3-fold.
for s = { 'ellipse', '3fold' }
    shape = s{1}; %#ok<NASGU>
    fprintf('\n=== %s ===\n',shape);
    % Edit test_manifold_cauchy_second_order.m shape line, or use the
    % parameterized function below for automated studies.
    [N_list,dt_list,err,EOC]=manifold_cauchy_study_ZEC(shape,0.1,0,64,0.01,5);
    disp(table(N_list(:),dt_list(:),err(:),EOC(:),'VariableNames',{'N','dt','Merror','EOC'}));
end
