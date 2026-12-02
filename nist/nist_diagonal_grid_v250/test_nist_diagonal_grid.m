function test_nist_diagonal_grid(problems,bases,sources,matlabSources)
%TEST_NIST_DIAGONAL_GRID Common budgets, memory skips, gaps and node classes.
plan=nist_diagonal_plan(problems,8);
assert(height(plan)==192 && all(plan.M==plan.Nhat));
assert(all(plan.N(plan.variant=="with_m2")==2));
assert(all(isnan(plan.N(plan.variant=="without_m2"))));
assert(all(plan.target_time_limit(plan.epsilon_relative==0.01)==1000));
gauss=plan.problem_id=="Gauss1";
assert(all(plan.resource_blocked(gauss & ismember(plan.M,[9,17]))));
assert(~any(plan.resource_blocked(~gauss)));
p=problems{1}; spec=plan(plan.problem_id==string(p.id)&plan.variant=="with_m2"& ...
    plan.epsilon_relative==0.01&plan.M==3,:);
options=nist_diagonal_options(bases{1},spec);
assert(options.TimeLimit==1000);
raw=fixture(p); st=struct('nodesReinserted',0,'precisionFallbackM1Evaluations',0, ...
    'm1Evaluations',1,'m2Evaluations',1,'m1SkippedByScreening',0);
record=nist_diagonal_record(raw,st,options,spec,"new_run");
assert(record.row.time_limit==1000 && record.row.target_time_limit==1000);
assert(record.row.nodes_expensive==1 && record.row.nodes_cheap==0);
assert(abs(record.row.gap_relative_percent-0.5)<1e-10);
bad=raw; bad.time_limit=999; rejected=false;
try, nist_diagonal_record(bad,st,options,spec,"new_run"); catch, rejected=true; end
assert(rejected,'A record with the wrong configured budget must be rejected.');
test=st; test.precisionFallbackM1Evaluations=1;
x=nist_diagonal_metrics(raw,test,options); assert(~x.node_cost_counts_available);
test.nodesWithM1=1; test.nodesWithoutM1=0;
x=nist_diagonal_metrics(raw,test,options); assert(x.nodes_expensive==1);
zero=raw; zero.objective_scaled=0; zero.dual_bound_scaled=0;
x=nist_diagonal_metrics(zero,st,options); assert(x.gap_relative_scaled==0);
gap=raw; gap.dual_bound_scaled=0;
x=nist_diagonal_metrics(gap,st,options); assert(x.gap_relative_percent==100);
bad=raw; bad.dual_bound_scaled=2;
x=nist_diagonal_metrics(bad,st,options); assert(~x.bounds_consistent);
folder=tempname; mkdir(folder); cleanup=onCleanup(@()rmdir(folder,'s')); %#ok<NASGU>
manifest=struct('problems',{{p}},'baseOptions',{{bases{1}}}, ...
    'matlabSources',matlabSources,'experimentSources',sources);
[out,summary,progress]=nist_diagonal_write({record},plan,manifest,folder);
assert(height(out)==1 && height(progress)==192);
assert(sum(summary.completed)+sum(summary.pending)+sum(summary.resource_skipped)==192);
assert(isfile(fullfile(folder,'nist_diagonal_grid_results.mat')));
fprintf('Diagonal study self-tests passed: common budgets, memory skips, gaps, node partitions and partial reports.\n');
end
function t=fixture(p)
r=struct('instance_id',string(p.instance_id),'problem_id',string(p.id),'case_id',"rel_0p01", ...
    'solver',"BnB",'status',"paper_gap",'certified',true,'objective_scaled',1, ...
    'dual_bound_scaled',0.995,'rss',p.objectiveScale,'dual_bound_rss',0.995*p.objectiveScale, ...
    'objective_scale',p.objectiveScale,'wall_time',2,'time_limit',1000,'par2',2, ...
    'epsilon_relative',0.01,'epsilon_absolute',1e-10,'nodes_visited',1, ...
    'pruned_tolerance_only',1,'pruned_at_incumbent',0,'pruned_total',1, ...
    'm1_evaluations',1,'m2_evaluations',1,'m1_qp_retries',0,'m2_qp_retries',0, ...
    'm1_unavailable_bounds',0,'m2_unavailable_evaluations',0,'error_message',"");
t=struct2table(r);
end
