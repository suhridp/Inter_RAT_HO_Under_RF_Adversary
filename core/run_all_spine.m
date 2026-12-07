function M = run_all_spine(opts)
%RUN_ALL_SPINE  Execute and SAVE the full storyline spine at paper scale, unattended.
%
%   M = run_all_spine()                         % all groups, nDep=24
%   M = run_all_spine(struct('quick',true))     % smoke test, nDep=6 (verify it all runs)
%   M = run_all_spine(struct('only',{{'exp71','exp106'}}))   % subset by tag
%   M = run_all_spine(struct('cellLoads',[0.5 0.7 0.9]))     % exp124 congestion points
%   M = run_all_spine(struct('preserveCanonical',true))      % don't overwrite current project CSVs
%
% Behaviour (corrected after auditing the experiments):
%  * Each experiment writes to ITS canonical artifacts dir. That dir is NOT the
%    same for all of them: exp118 and exp122 write to <core>/artifacts; every
%    other experiment writes to <projectRoot>/artifacts. This driver resolves
%    each path and captures the canonical outputs after the run. (No experiment
%    reads an 'outputPath' option; isolation is done by this driver, not the exp.)
%  * Every run also gets an isolated provenance copy under
%    <projectRoot>/artifacts/SPINE_RUNS/<runId>/outputs/<tag>[_cond]/.
%  * By default the fresh canonical CSVs are LEFT IN PLACE so the figure
%    pipeline sees them. preserveCanonical=true restores any pre-existing CSVs
%    afterwards (non-destructive reproducibility run).
%  * One experiment failing never stops the batch. nDep=24; exp116 uses nSeedRuns.
%
% Writes, in the run dir: SPINE_RUN_MANIFEST.csv (status/elapsed/seed/outputs per
% step) and SPINE_RUN_LOG.txt (full console log -- paste this back).
%
% Tip: run quick=true FIRST to confirm every function runs, then the full batch.

if nargin<1, opts=struct(); end
quick   = getdef(opts,'quick',false);
nDep    = getdef(opts,'nDep', 6 + 18*(~quick));      % 6 for smoke, else 24
seedBase= getdef(opts,'rngSeed',20261203);
only    = getdef(opts,'only',{});
if ischar(only)||isstring(only), only=cellstr(only); end
if isempty(only), only={}; end
preserve= getdef(opts,'preserveCanonical',false);
cellLoads=getdef(opts,'cellLoads',[0.5 0.7 0.9]); cellLoads=unique(cellLoads(:).');
if any(~isfinite(cellLoads)|cellLoads<0|cellLoads>0.9)
  error('cellLoads must be finite values in [0,0.9].');
end

coreDir    = fileparts(mfilename('fullpath'));
projectRoot= fileparts(coreDir);
coreArt    = fullfile(coreDir,'artifacts');
projArt    = fullfile(projectRoot,'artifacts');
runId      = [datestr(now,'yyyymmdd_HHMMSSFFF') '_seed' num2str(seedBase)];
runDir     = fullfile(projArt,'SPINE_RUNS',runId);
runOutDir  = fullfile(runDir,'outputs');
if ~exist(runOutDir,'dir'), mkdir(runOutDir); end
logPath    = fullfile(runDir,'SPINE_RUN_LOG.txt');
diary(logPath); diary on; co=onCleanup(@() diary('off')); %#ok<NASGU>

fprintf('\n================ PAPER SPINE RUN ================\n');
fprintf('runId=%s | nDep=%d | quick=%d | seedBase=%d | preserveCanonical=%d\n',runId,nDep,quick,seedBase,preserve);
fprintf('coreArt=%s\nprojArt=%s\nrunDir =%s\n',coreArt,projArt,runDir);
fprintf('MATLAB=%s | computer=%s | started=%s\n',version,computer,datestr(now,30));

% spec rows: {tag, group, fn, refs}; refs is N-by-2 {location, filename}, location in {'core','project'}
S = {
 'exp100','geometry',   @run_exp100_realistic_headline,        {'project','EXP100_realistic_headline.csv'}
 'exp101','geometry',   @run_exp101_mobile_adversary,          {'project','EXP101_mobile_adversary.csv'}
 'exp102','geometry',   @run_exp102_victim_tracking,           {'project','EXP102_victim_tracking.csv'}
 'exp120','keystone',   @run_exp120_b2_leg_decomposition,      {'project','EXP120_b2_legs.csv'}
 'exp112','keystone',   @run_exp112_ttt_sweep,                 {'project','EXP112_ttt_sweep.csv'}
 'exp119','keystone',   @run_exp119_strength_doseresponse,     {'project','EXP119_strength_doseresponse.csv'}
 'exp106','mechanism',  @run_exp106_premature_delayed_mobile,  {'project','EXP106_premature_delayed.csv'}
 'exp72', 'mechanism',  @run_exp72_escape_stages,              {'project','EXP72_escape_stages.csv'}
 'exp48', 'mechanism',  @run_exp48_rlf_2x2,                    {'project','EXP48_rlf_2x2.csv'}
 'exp105','mechanism',  @run_exp105_pingpong_taxonomy,         {'project','EXP105_pingpong_taxonomy.csv'}
 'exp107','mechanism',  @run_exp107_pingpong_mobile,           {'project','EXP107_pingpong_mobile.csv'}
 'exp71', 'integrated', @run_exp71_integrated_comparison,      {'project','EXP71_integrated.csv'}
 'exp124','scale',      @run_exp124_density_speed_crossed,     {'project','EXP124_density_speed_crossed.csv'}
 'exp118','control',    @run_exp118_multiarch_predictive,      {'core','EXP118_multiarch_predictive.csv'}
 'exp122','control',    @run_exp122_predictive_cho_attack_cost,{'core','EXP122_attacker_c_curve.csv';'project','EXP122_predictive_cho_attack_cost.csv'}
 'exp123','control',    @run_exp123_attack_cost_map,           {'project','EXP123_predCHO_surface.csv';'project','EXP123_dmin_vs_power_CI.csv';'project','EXP123_surface_CI.csv';'project','EXP123_paired_dmin_diff_CI.csv'}
 'exp113','control',    @run_exp113_ho_comparison,             {'project','EXP113_ho_comparison.csv'}
 'exp116','detector',   @run_exp116_cia2_detector,             {'project','EXP116_cia2_heldout.csv';'project','EXP116_cia2_evasion.csv';'project','EXP116_rocpr_vs_power.csv';'project','EXP116_roc_curve.csv';'project','EXP116_pr_curve.csv'}
 'exp126','certificate',@run_exp126_interference_invariant,    {'project','EXP126_delay_vs_prediction.csv';'project','EXP126_fire_vs_D.csv';'project','EXP126_summary.csv'}
 'exp103','defense',    @run_exp103_mobility_aware_defense,    {'project','EXP103_mobility_aware_defence.csv'}
 'exp109','defense',    @run_exp109_mie_adaptive,              {'project','EXP109_mie_adaptive.csv'}
 'exp111','defense',    @run_exp111_feasibility_validation,    {'project','EXP111_feasibility.csv'}
};
allTags=S(:,1);

if ~isempty(only)
  unknown=setdiff(only,S(:,1).');
  if ~isempty(unknown), error('Unknown experiment tag(s): %s',strjoin(unknown,', ')); end
  S=S(ismember(S(:,1),only),:);
end

records=struct('exp',{},'group',{},'condition',{},'status',{},'elapsed_s',{}, ...
  'rngSeed',{},'nDep',{},'options_json',{},'outputs',{},'error',{});
curgrp='';
for k=1:size(S,1)
  tag=S{k,1}; group=S{k,2}; fn=S{k,3}; refs=S{k,4};
  if ~strcmp(group,curgrp), curgrp=group; fprintf('\n----- %s -----\n',upper(curgrp)); end
  % Keep a tag's seed identical whether running the full suite or `only`.
  seed=seedBase+find(strcmp(allTags,tag),1)-1;
  if strcmp(tag,'exp116'), callOpts=struct('nSeedRuns',max(8,round(nDep/3)),'rngSeed',seed);
  else,                    callOpts=struct('nDep',nDep,'rngSeed',seed); end

  if strcmp(tag,'exp124')
    R=runAndRecord(tag,group,'defaultLoad',fn,callOpts,refs,coreArt,projArt,runOutDir,seed,nDep,preserve);
    defaultSaved=strcmp(R.status,'ok');
    records(end+1)=R; writeManifest(records,runDir); %#ok<AGROW>
    for q=1:numel(cellLoads)
      L=cellLoads(q); cond=sprintf('cellLoad_%0.2f',L);
      lo=struct('nDep',nDep,'rngSeed',seed,'cellLoad',L);
      R=runAndRecord(tag,group,cond,fn,lo,refs,coreArt,projArt,runOutDir,seed,nDep,preserve);
      records(end+1)=R; writeManifest(records,runDir); %#ok<AGROW>
    end
    % Leave the canonical EXP-124 filename at the default-load condition;
    % all additional cellLoad runs remain isolated in this run's output tree.
    if ~preserve && defaultSaved
      baseline=fullfile(runOutDir,'exp124_defaultLoad','EXP124_density_speed_crossed.csv');
      if exist(baseline,'file'), copyfile(baseline,fullfile(projArt,'EXP124_density_speed_crossed.csv'),'f'); end
    end
    continue;
  end

  R=runAndRecord(tag,group,'',fn,callOpts,refs,coreArt,projArt,runOutDir,seed,nDep,preserve);
  records(end+1)=R; writeManifest(records,runDir); %#ok<AGROW>
end

M=writeManifest(records,runDir);
nok=sum(strcmp({records.status},'ok')); nf=sum(strcmp({records.status},'FAIL'));
npart=sum(strcmp({records.status},'partial')|strcmp({records.status},'NO_OUTPUT'));
fprintf('\n================ SPINE DONE ================\n');
fprintf('%d steps: %d ok, %d partial/no-output, %d failed. total %.1f min. finished %s\n',...
  numel(records),nok,npart,nf,sum([records.elapsed_s])/60,datestr(now));
if nf>0,    fprintf(2,'FAILED : %s\n',strjoin(unique({records(strcmp({records.status},'FAIL')).exp}),', ')); end
if npart>0, fprintf(2,'PARTIAL: check these produced fewer CSVs than expected\n'); end
fprintf('manifest -> %s\nlog      -> %s\n',fullfile(runDir,'SPINE_RUN_MANIFEST.csv'),logPath);
disp(M);
diary off;
end

% ------------------------------------------------------------------ helpers
function R = runAndRecord(tag,group,cond,fn,callOpts,refs,coreArt,projArt,runOutDir,seed,nDep,preserve)
R=struct('exp',tag,'group',group,'condition',cond,'status','','elapsed_s',0, ...
  'rngSeed',seed,'nDep',nDep,'options_json',jsonencode(callOpts),'outputs','','error','');
lbl=tag; if ~isempty(cond), lbl=[tag '_' cond]; end   % define before first use
nf=size(refs,1); canon=cell(nf,1); bkp=cell(nf,1);
hadOld=false(nf,1);
preDir=fullfile(fileparts(runOutDir),'preexisting',lbl);
if ~exist(preDir,'dir'), mkdir(preDir); end
for i=1:nf
  d=projArt; if strcmp(refs{i,1},'core'), d=coreArt; end
  if ~exist(d,'dir'), mkdir(d); end
  canon{i}=fullfile(d,refs{i,2});
  bkp{i}=fullfile(preDir,refs{i,2});
end
try
  % Archive then clear expected outputs so an old CSV cannot satisfy this run.
  for i=1:nf
    if exist(canon{i},'file')
      [ok,msg]=copyfile(canon{i},bkp{i},'f');
      if ~ok, error('Could not archive prior output %s: %s',canon{i},msg); end
      hadOld(i)=true;
    end
  end
  for i=1:nf
    if exist(canon{i},'file'), delete(canon{i}); end
  end
catch ME
  for i=1:nf
    if hadOld(i) && exist(bkp{i},'file'), copyfile(bkp{i},canon{i},'f'); end
  end
  rethrow(ME);
end
fprintf('\n[%s] seed=%d ...\n',lbl,seed);
t0=tic;
try
  fn(callOpts);
  R.elapsed_s=toc(t0);
  destdir=fullfile(runOutDir,lbl); if ~exist(destdir,'dir'), mkdir(destdir); end
  got={};
  for i=1:nf
    if exist(canon{i},'file')
      info=dir(canon{i});
      if ~isempty(info) && info.bytes>0
        [ok,msg]=copyfile(canon{i},fullfile(destdir,refs{i,2}),'f');
        if ~ok, error('Could not snapshot output %s: %s',canon{i},msg); end
        got{end+1}=refs{i,2}; %#ok<AGROW>
      end
    end
  end
  R.outputs=strjoin(got,';');
  if numel(got)==nf, R.status='ok'; fprintf('[%s] OK (%.1fs) -> %d/%d csv\n',lbl,R.elapsed_s,numel(got),nf);
  elseif isempty(got), R.status='NO_OUTPUT'; fprintf(2,'[%s] ran but wrote NO expected csv (%.1fs)\n',lbl,R.elapsed_s);
  else, R.status='partial'; fprintf(2,'[%s] partial: %d/%d csv (%.1fs)\n',lbl,numel(got),nf,R.elapsed_s); end
catch ME
  R.elapsed_s=toc(t0); R.status='FAIL'; R.error=ME.message;
  fprintf(2,'[%s] FAILED: %s\n',lbl,ME.message);
end
if preserve
  for i=1:nf
    if exist(canon{i},'file'), delete(canon{i}); end
    if hadOld(i) && exist(bkp{i},'file'), copyfile(bkp{i},canon{i},'f'); end
  end
end
end

function M = writeManifest(records,runDir)
M=struct2table(records,'AsArray',true);
if ~exist(runDir,'dir'), mkdir(runDir); end
writetable(M,fullfile(runDir,'SPINE_RUN_MANIFEST.csv'));
end

function v = getdef(s,f,d)
if isfield(s,f), v=s.(f); else, v=d; end
end
