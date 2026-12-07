function generate_paper_figures(artdir, figdir)
% GENERATE_PAPER_FIGURES  Build figures in the manuscript's scientific story order.
% Reads artifacts/*.csv only (never recomputes experiments). Story: measurement-leg mechanism,
% causal escape-denial evidence, EPRE/schedule sensitivity, mobility and geometry, predictive
% attack cost and generalization, then defence cost and limits. Missing inputs are skipped with
% a warning. See evidence/ARTIFACT_INPUT_MANIFEST.md for the source run of each CSV.
%
%   generate_paper_figures                 % artifacts/ -> figures/ under the repo root
%   generate_paper_figures(art, fig)       % explicit dirs
%
% Honest-label contract (frozen in PAPER_TABLES): three attacker quantities kept distinct --
% transmit EIRP (dBm), received jammer power P_v (dBm), burst duration D (s). exp120 conclusion is
% conditional ("no premature events under tested conditions"), not a universal immunity theorem.
% ------------------------------------------------------------------------
rCore=fileparts(mfilename('fullpath'));            % folder containing this generator
rUp=fileparts(rCore);                              % parent project folder
if nargin<1||isempty(artdir)                       % prefer packaged artifacts, then project/cwd artifacts
  artdir={fullfile(rCore,'artifacts'),fullfile(rUp,'artifacts'),fullfile(pwd,'artifacts')};
elseif ischar(artdir)||isstring(artdir), artdir=cellstr(artdir);
end
if nargin<2||isempty(figdir), figdir=fullfile(rCore,'figures'); end
if ~exist(figdir,'dir'), mkdir(figdir); end
manifest(artdir);                                  % report which expected CSVs are found and where
set(groot,'defaultAxesFontName','Helvetica','defaultAxesFontSize',11,'defaultLineLineWidth',1.6);
CL.react=[0.12 0.35 0.68]; CL.cho=[0.90 0.55 0.10]; CL.pred=[0.78 0.15 0.15];       % scheme colors (consistent everywhere)
CL.rsrp=[0.15 0.55 0.25]; CL.sinr=[0.78 0.15 0.15]; CL.mie=[0.40 0.20 0.60];
fprintf('GENERATE_PAPER_FIGURES | %d artifact root(s), figures -> %s\n',numel(cellstr(artdir)),figdir);

fig3_b2_legs(artdir,figdir,CL);                % 1. Measurement-leg keystone (exp120)
fig4_doseresponse(artdir,figdir,CL);            % 5. Trigger/outage dose response (exp119)
fig_pingpong(artdir,figdir,CL);                 % 6. Return oscillation (exp107; exp105 taxonomy)
fig9_static_vs_moving(artdir,figdir,CL);        % 7. Attacker footprint (exp117)
fig10_density_speed(artdir,figdir,CL);          % 8. EXP124 paired UE/speed/load sweep
fig2_poisoning_surface(artdir,figdir,CL);       % 10. Predictive attack-cost map (exp123)
fig1_clean_vs_attacked(artdir,figdir,CL);       % 12. Architecture cost/benefit (exp113)
fig6_mie_cost_benefit(artdir,figdir,CL);        % 13. MIE tradeoff (exp113)
fig_guard_band(artdir,figdir,CL);               % 14. Execution guard (exp122)
fig_certificate(artdir,figdir,CL);              % 15. Certificate calibration (exp126)
fig7_cia2_rocpr(artdir,figdir,CL);               % 13. Learned vs linear detection (exp116)
generate_story_supplement(artdir,figdir);        % Adds causal, stage, EPRE and generalization figures
fprintf('Done. Figures (PDF+PNG) in %s\n',figdir);
end

% ---- helpers ------------------------------------------------------------
function f=firstfile(dirs,name)                    % first existing <dir>/<name> across the candidate roots
if ischar(dirs)||isstring(dirs), dirs=cellstr(dirs); end
f=''; for i=1:numel(dirs), c=fullfile(dirs{i},name); if exist(c,'file'), f=c; return; end, end
end
function T=rd(artdir,name)
f=firstfile(artdir,name);
if ~isempty(f), T=readtable(f); else, T=[]; warning('missing %s -- figure skipped',name); end
end
function M=rdm(artdir,name)
f=firstfile(artdir,name);
if ~isempty(f), M=readmatrix(f); else, M=[]; warning('missing %s -- figure skipped',name); end
end
function manifest(dirs)
if ischar(dirs)||isstring(dirs), dirs=cellstr(dirs); end
need={'EXP48_rlf_2x2.csv','EXP72_escape_stages.csv','EXP100_realistic_headline.csv',...
      'EXP113_ho_comparison.csv','EXP123_predCHO_surface.csv','EXP123_dmin_vs_power_CI.csv',...
      'EXP120_b2_legs.csv','EXP119_strength_doseresponse.csv','EXP100_realistic_headline.csv',...
      'EXP116_roc_curve.csv','EXP116_pr_curve.csv','EXP116_rocpr_vs_power.csv',...
      'EXP117_static_vs_moving.csv','EXP102_victim_tracking.csv','EXP122_attacker_c_curve.csv',...
      'EXP126_delay_vs_prediction.csv','EXP126_fire_vs_D.csv','EXP126_summary.csv',...
      'EXP105_pingpong_taxonomy.csv','EXP107_pingpong_mobile.csv','EXP128_generalization.csv',...
      'EXP124_density_speed_defaultLoad.csv','EXP124_density_speed_load050.csv',...
      'EXP124_density_speed_load070.csv','EXP124_density_speed_load090.csv'};
fprintf('  input manifest (searching %d root(s)):\n',numel(dirs));
for i=1:numel(need), f=firstfile(dirs,need{i});
  if ~isempty(f), fprintf('    [found] %-34s  <- %s\n',need{i},fileparts(f));
  else, fprintf('    [MISS ] %-34s  (re-run its experiment)\n',need{i}); end
end
end
function save_fig(figdir,tag)
% Normalize theme-dependent MATLAB defaults at export time. Some machines run
% dark axes themes even when the figure window itself is white; that produced
% black panels and low-contrast labels in the paper PDFs.
fig=gcf; set(fig,'Color','w','InvertHardcopy','off');
axs=findall(fig,'Type','axes');
for k=1:numel(axs)
  set(axs(k),'Color','w','XColor',[0.12 0.12 0.12],'YColor',[0.12 0.12 0.12],...
    'GridColor',[0.72 0.72 0.72],'GridAlpha',0.35,'MinorGridColor',[0.82 0.82 0.82],...
    'MinorGridAlpha',0.25,'FontName','Helvetica','FontSize',11,'LineWidth',0.9,...
    'Layer','top');
  try, axs(k).Toolbar.Visible='off'; catch, end
  try, axs(k).Title.Color=[0.08 0.08 0.08]; axs(k).Title.FontSize=13; end
  try, axs(k).XLabel.Color=[0.08 0.08 0.08]; axs(k).XLabel.FontSize=11; end
  try, axs(k).YLabel.Color=[0.08 0.08 0.08]; axs(k).YLabel.FontSize=11; end
end
tx=findall(fig,'Type','text');
for k=1:numel(tx)
  try, tx(k).Color=[0.08 0.08 0.08]; end
  try, if tx(k).FontSize<9, tx(k).FontSize=9; end, end
end
lgs=findall(fig,'Type','legend');
for k=1:numel(lgs)
  try, set(lgs(k),'Color','w','TextColor',[0.08 0.08 0.08],...
      'EdgeColor',[0.55 0.55 0.55],'FontSize',9,'Box','on'); catch, end
end
cbs=findall(fig,'Type','ColorBar');
for k=1:numel(cbs)
  try, cbs(k).Color=[0.12 0.12 0.12]; cbs(k).Label.Color=[0.08 0.08 0.08]; end
end
exportgraphics(fig,fullfile(figdir,[tag '.pdf']),'ContentType','vector','BackgroundColor','white');
exportgraphics(fig,fullfile(figdir,[tag '.png']),'Resolution',300,'BackgroundColor','white');
fprintf('  %s\n',tag);
end

% ========================================================================
function fig1_clean_vs_attacked(artdir,figdir,CL)
T=rd(artdir,'EXP113_ho_comparison.csv'); if isempty(T), return; end
sch=string(T.scheme); M=[T.attack_rlf_pct T.benign_falseHO_pct T.clean_interv_pct];
figure('Color','w','Position',[80 80 760 380]); b=bar(M,'grouped'); grid on;
b(1).FaceColor=CL.sinr; b(2).FaceColor=CL.cho; b(3).FaceColor=[0.5 0.5 0.5];
set(gca,'XTickLabel',sch); ylabel('percent of UEs'); ylim([0 max(M(:))*1.25+1]);
legend({'attack RLF (under attack)','false HO (benign)','clean intervention (benign)'},'Location','northwest');
title('Fig. 1  Mobility architectures: cost clean vs under attack');
save_fig(figdir,'fig1_clean_vs_attacked');
end

% ========================================================================
function fig2_poisoning_surface(artdir,figdir,CL)
S=rdm(artdir,'EXP123_predCHO_surface.csv'); D=rdm(artdir,'EXP123_dmin_vs_power_CI.csv');
if isempty(S), return; end
Dl=S(1,2:end); eir=S(2:end,1); P=S(2:end,2:end);                                 % pred-CHO P(unintended HO) %
figure('Color','w','Position',[80 80 820 460]);
imagesc(Dl,eir,P); set(gca,'YDir','normal'); colormap(parula); cb=colorbar; cb.Label.String='pred-CHO  P(unintended HO)  %';
xlabel('burst duration  D  (s)'); ylabel('attacker EIRP  (dBm)'); hold on;
if ~isempty(D)
  eP=D(:,1); dR=D(:,3); dC=D(:,4); dPd=D(:,5); loR=D(:,6); loC=D(:,7); loP=D(:,8); hiR=D(:,9); hiC=D(:,10); hiP=D(:,11);
  he(dR,loR,hiR,eP,CL.react); he(dC,loC,hiC,eP,CL.cho); he(dPd,loP,hiP,eP,CL.pred);
  pr=plot(dR,eP,'-o','Color',CL.react,'MarkerFaceColor',CL.react);
  pc=plot(dC,eP,'-s','Color',CL.cho,'MarkerFaceColor',CL.cho);
  pp=plot(dPd,eP,'-^','Color',CL.pred,'MarkerFaceColor',CL.pred);
  legend([pr pc pp],{'reactive  D_{min}','CHO  D_{min}','pred-CHO  D_{min}'},'Location','northeast','TextColor','w','Color','k');
end
title('Fig. 2  Predictive-CHO attack-cost surface (lower-left = cheaper; pred-CHO is cheapest at every power)');
save_fig(figdir,'fig2_poisoning_surface');
  function he(x,lo,hi,y,c)                                                        % horizontal CI whiskers on D_min
    for i=1:numel(y), if isfinite(lo(i))&&isfinite(hi(i)), plot([lo(i) hi(i)],[y(i) y(i)],'-','Color',c,'LineWidth',1.1); end, end
  end
end

% ========================================================================
function fig3_b2_legs(artdir,figdir,CL)
T=rd(artdir,'EXP120_b2_legs.csv'); if isempty(T), return; end
lab=string(T.trigger)+newline+string(T.interf)+newline+"prem "+compose('%.0f%%',T.premature_pct);
figure('Color','w','Position',[80 80 1180 540]); b=bar([T.dServLeg_s T.dNbrLeg_s],'grouped'); grid on;
b(1).FaceColor=CL.sinr; b(2).FaceColor=CL.react;
set(gca,'XTickLabel',lab,'XTickLabelRotation',0); ylabel('Leg crossing-time shift (s; positive = earlier)');
legend({'serving-leg shift','neighbour-leg shift'},'Location','northwest');
title('Event-B2 leg decomposition by trigger and interference leg');
save_fig(figdir,'fig3_b2_legs');
end

% ========================================================================
function fig4_doseresponse(artdir,figdir,CL)
T=rd(artdir,'EXP119_strength_doseresponse.csv'); if isempty(T), return; end
x=T.Pv_NR_dBm;
figure('Color','w','Position',[80 80 760 400]); hold on; grid on;
plot(x,T.premat_SINR_pct,'-o','Color',CL.sinr); plot(x,T.premat_RSRP_pct,'-s','Color',CL.rsrp);
plot(x,T.RLF_pct,'-^','Color',CL.react); plot(x,T.ICMdetect_pct,'-d','Color',[0.5 0.5 0.5]);
xlabel('received jammer power  P_v  (dBm)'); ylabel('percent of UEs'); ylim([-2 102]);
legend({'premature SINR-B2','premature RSRP-B2 (flat 0)','RLF / outage','ICM detect'},'Location','east');
title('Fig. 4  Strength dose-response: two-regime (premature \rightarrow outage); RSRP-B2 flat');
save_fig(figdir,'fig4_doseresponse');
end

% ========================================================================
function fig5_escape_denial(artdir,figdir,CL)
T=rd(artdir,'EXP100_realistic_headline.csv'); if isempty(T), return; end
arms=string(T.arm); u=unique(arms,'stable'); m=zeros(numel(u),1); lo=m; hi=m;
for i=1:numel(u), k=arms==u(i); m(i)=mean(T.rlf_pct(k)); lo(i)=mean(T.lo(k)); hi(i)=mean(T.hi(k)); end
figure('Color','w','Position',[80 80 680 380]); b=bar(m,'FaceColor',CL.react); grid on; hold on;
errorbar(1:numel(u),m,m-lo,hi-m,'k','LineStyle','none','LineWidth',1.1);
set(gca,'XTickLabel',u); ylabel('serving-outage / RLF  (% of UEs)');
title('Fig. 5  Two-band escape denial by arm (cluster 95% CI)');
save_fig(figdir,'fig5_escape_denial');
end

% ========================================================================
function fig6_mie_cost_benefit(artdir,figdir,CL)
T=rd(artdir,'EXP113_ho_comparison.csv'); if isempty(T), return; end
sch=string(T.scheme); figure('Color','w','Position',[80 80 720 390]);
M=[T.attack_rlf_pct T.clean_interv_pct]; b=bar(M,'grouped'); grid on;
b(1).FaceColor=CL.sinr; b(2).FaceColor=CL.mie;
set(gca,'XTickLabel',sch); ylabel('percent of UEs');
legend({'attack RLF (benefit: lower=better)','clean intervention (cost)'},'Location','northwest');
title('Fig. 6  MIE: attack benefit beside clean cost ("never worse" is a design property of the escape rule)');
save_fig(figdir,'fig6_mie_cost_benefit');
end

% ========================================================================
function fig7_cia2_rocpr(artdir,figdir,CL)
RC=rdm(artdir,'EXP116_roc_curve.csv'); PRc=rdm(artdir,'EXP116_pr_curve.csv'); VP=rdm(artdir,'EXP116_rocpr_vs_power.csv');
if isempty(RC)&&isempty(VP), return; end
figure('Color','w','Position',[60 60 1040 360]);
if ~isempty(RC)
  subplot(1,3,1); hold on; grid on; plot(RC(:,1),RC(:,2),'-','Color',CL.pred); plot(RC(:,3),RC(:,4),'--','Color',[0.4 0.4 0.4]);
  plot([0 1],[0 1],':k'); xlabel('FPR'); ylabel('TPR'); title('ROC @ 30 dBm'); legend({'CIA^2','LDA'},'Location','southeast'); axis square;
end
if ~isempty(PRc)
  subplot(1,3,2); hold on; grid on; plot(PRc(:,1),PRc(:,2),'-','Color',CL.pred); plot(PRc(:,3),PRc(:,4),'--','Color',[0.4 0.4 0.4]);
  xlabel('recall'); ylabel('precision'); ylim([0 1.02]); title('PR @ 30 dBm'); legend({'CIA^2','LDA'},'Location','southwest'); axis square;
end
if ~isempty(VP)
  subplot(1,3,3); hold on; grid on; e=VP(:,1);
  fill([e;flipud(e)],[VP(:,3);flipud(VP(:,4))],CL.pred,'FaceAlpha',0.15,'EdgeColor','none');
  plot(e,VP(:,2),'-o','Color',CL.pred); plot(e,VP(:,6),'--s','Color',[0.4 0.4 0.4]);
  xlabel('attacker EIRP (dBm)'); ylabel('ROC-AUC'); ylim([0.4 1.02]); title('AUC vs power (95% CI, CIA^2)'); legend({'CIA^2 CI','CIA^2','LDA'},'Location','southwest');
end
sgtitle('Fig. 7  CIA^2 \approx linear baseline within CIs (ML premium not significant)');
save_fig(figdir,'fig7_cia2_rocpr');
end

% ========================================================================
function fig10_density_speed(artdir,figdir,CL)
% The current EXP124 outputs are split by activity load and include paired
% clean/attacked outcomes. The old crossed CSV has a legacy schema.
files={'EXP124_density_speed_defaultLoad.csv','EXP124_density_speed_load050.csv',...
       'EXP124_density_speed_load070.csv','EXP124_density_speed_load090.csv'};
loads=[0.10 0.50 0.70 0.90]; T=cell(size(files));
for q=1:numel(files), T{q}=rd(artdir,files{q}); if isempty(T{q}), return; end, end
modes={'static','roaming','tracking'};
% Fixed high-contrast palette: avoid MATLAB's machine/theme-dependent defaults.
colors=[0.00 0.32 0.60; 0.80 0.25 0.05; 0.12 0.48 0.27; 0.48 0.22 0.58];
figure('Color','w','InvertHardcopy','off','Position',[50 50 1320 900]);
tl=tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
for mi=1:numel(modes)
  ax=nexttile(tl); hold(ax,'on'); grid(ax,'on');
  for q=1:numel(files)
    A=T{q}; mask=string(A.mode)==modes{mi} & A.speed_mps==10;
    [x,o]=sort(A.Nue(mask)); y=A.margin_pct(mask); y=y(o);
    plot(ax,x,y,'-o','Color',colors(q,:),'LineWidth',2.0,'MarkerSize',7,...
      'DisplayName',sprintf('cellLoad = %.2f',loads(q)));
  end
  xlabel(ax,'UE population'); ylabel(ax,'Paired outage margin (pp)');
  title(ax,modes{mi},'FontSize',15,'FontWeight','bold');
  if mi==1
    lg=legend(ax,'Location','best'); set(lg,'Color','w','TextColor',[0.08 0.08 0.08],...
      'EdgeColor',[0.55 0.55 0.55],'FontSize',10,'Box','on');
  end
end
ax=nexttile(tl); hold(ax,'on'); grid(ax,'on');
speeds=unique(T{1}.speed_mps,'sorted');
for si=1:numel(speeds)
  y=nan(size(loads));
  for q=1:numel(files)
    A=T{q}; z=A.clean_pct(A.speed_mps==speeds(si)); y(q)=mean(z,'omitnan');
  end
  plot(ax,loads,y,'-o','Color',colors(si,:),'LineWidth',2.0,'MarkerSize',7,...
    'DisplayName',sprintf('%g m/s',speeds(si)));
end
xlabel(ax,'Configured per-cell activity load'); ylabel(ax,'Clean outage (%)');
title(ax,'Clean baseline across load','FontSize',15,'FontWeight','bold');
lg=legend(ax,'Location','best'); set(lg,'Color','w','TextColor',[0.08 0.08 0.08],...
  'EdgeColor',[0.55 0.55 0.55],'FontSize',10,'Box','on');
% Force legible white axes and dark labels even when MATLAB is using a dark theme.
axs=findall(gcf,'Type','axes');
for k=1:numel(axs)
  set(axs(k),'Color','w','XColor',[0.10 0.10 0.10],'YColor',[0.10 0.10 0.10],...
    'GridColor',[0.72 0.72 0.72],'GridAlpha',0.45,'LineWidth',1.0,...
    'FontName','Helvetica','FontSize',12,'Layer','top');
end
set(findall(gcf,'Type','text'),'Color',[0.08 0.08 0.08]);
title(tl,'EXP124: paired UE-count effects and activity-load baseline',...
  'FontSize',17,'FontWeight','bold','Color',[0.05 0.05 0.05]);
save_fig(figdir,'fig10_density_speed');
end

function fig9_static_vs_moving(artdir,figdir,CL)
T=rd(artdir,'EXP117_static_vs_moving.csv'); if isempty(T), return; end
md=string(T.mode); U=unique(T.Nue,'stable');
figure('Color','w','Position',[60 60 1040 340]);
% panel 1: hit %   panel 2: TPR %   panel 3: RMSE (m)
mk={'-o','-s'}; cols={CL.react,CL.sinr}; modes=unique(md,'stable');
pan={'hit_pct','TPR_pct','RMSE_m'}; ttl={'affected-UE hit %','detector TPR %','spatial RMSE (m)'};
for p=1:3
  subplot(1,3,p); hold on; grid on;
  for mi=1:numel(modes)
    k=md==modes(mi); x=T.Nue(k); y=T.(pan{p})(k); [x,o]=sort(x); y=y(o);
    plot(x,y,mk{min(mi,2)},'Color',cols{min(mi,2)},'MarkerFaceColor',cols{min(mi,2)});
  end
  xlabel('UE loading (count)'); ylabel(ttl{p}); if p==1, legend(cellstr(modes),'Location','best'); end
end
sgtitle('Fig. 9  Attacker geometry: static (hotspot) vs roaming across UE loading');
save_fig(figdir,'fig9_static_vs_moving');
end

function fig_pingpong(artdir,figdir,CL)
% Ping-pong (exp105 taxonomy + exp107 physical jammer). Headline: under an interference-only
% emitter, INTER-RAT ping-pong is inducible but INTRA-RAT is attack-invariant (uniform interference
% cancels in the same-band differential), and the return-gate defence suppresses the induced cycles.
T5=rd(artdir,'EXP105_pingpong_taxonomy.csv'); T7=rd(artdir,'EXP107_pingpong_mobile.csv');
if isempty(T5)&&isempty(T7), return; end
figure('Color','w','Position',[60 60 1000 380]);
if ~isempty(T7)
  subplot(1,2,1); hold on; grid on; arms=string(T7.arm);
  M=[T7.intra_cyc T7.inter_cyc]; b=bar(M,'grouped'); b(1).FaceColor=CL.react; b(2).FaceColor=CL.sinr;
  ng=size(M,1); x1=(1:ng)-0.15; x2=(1:ng)+0.15;
  if any(strcmp('intra_lo',T7.Properties.VariableNames))
    errorbar(x1,T7.intra_cyc,T7.intra_cyc-T7.intra_lo,T7.intra_hi-T7.intra_cyc,'k','LineStyle','none');
    errorbar(x2,T7.inter_cyc,T7.inter_cyc-T7.inter_lo,T7.inter_hi-T7.inter_cyc,'k','LineStyle','none');
  end
  set(gca,'XTick',1:ng,'XTickLabel',arms); ylabel('ping-pong cycles / UE');
  legend({'intra-RAT','inter-RAT'},'Location','northwest');
  title('Physical jammer (exp107): inter-RAT inducible, intra-RAT attack-invariant');
end
if ~isempty(T5)
  subplot(1,2,2); hold on; grid on; arms=unique(string(T5.arm),'stable'); bins=unique(string(T5.bin),'stable');
  M=zeros(numel(arms),numel(bins)); L=M; H=M;
  for i=1:numel(arms), for j=1:numel(bins)
    k=string(T5.arm)==arms(i)&string(T5.bin)==bins(j);
    if any(k), M(i,j)=T5.cyc_per_ue(find(k,1)); L(i,j)=T5.lo(find(k,1)); H(i,j)=T5.hi(find(k,1)); end
  end, end
  b=bar(M,'grouped'); cmap=lines(numel(bins)); for j=1:numel(bins), b(j).FaceColor=cmap(j,:); end
  set(gca,'XTick',1:numel(arms),'XTickLabel',arms); ylabel('cycles / UE');
  legend(cellstr(bins),'Location','northeast');
  title('Taxonomy (exp105): clean / attacked / defended \times intra/inter, ABA/ABC');
end
sgtitle('Fig. — Inter-RAT ping-pong is inducible and defendable; intra-RAT is attack-invariant');
save_fig(figdir,'fig_pingpong');
end

function fig_certificate(artdir,figdir,CL)
% Interference-invariant certificate validation (exp126): the closed-form band edge D*(J) matches
% the measured minimum burst, and the CUSUM fires only above D* (band closed in closed form).
T=rd(artdir,'EXP126_delay_vs_prediction.csv'); M=rdm(artdir,'EXP126_fire_vs_D.csv');
if isempty(T)&&isempty(M), return; end
figure('Color','w','Position',[70 70 900 360]);
if ~isempty(T)
  subplot(1,2,1); hold on; grid on; [x,o]=sort(T.J_lin);
  plot(x,T.ED_pred_s(o),'-','Color',CL.pred,'LineWidth',2);
  yl=T.meas_lo(o); yh=T.meas_hi(o);
  errorbar(x,T.ED_meas_s(o),T.ED_meas_s(o)-yl,yh-T.ED_meas_s(o),'o','Color',CL.react,'MarkerFaceColor',CL.react,'LineStyle','none');
  set(gca,'XScale','log'); xlabel('received jammer power J (mW, log)'); ylabel('expected detection delay E[D] (s)');
  legend({'E[D]\approx2A\sigma^2/\Delta^2 T_s','measured mean  [95% CI]'},'Location','northeast');
  title('Band edge: formula vs measured');
end
if ~isempty(M)
  Dg=M(1,2:end); eir=M(2:end,1); F=M(2:end,2:end);
  subplot(1,2,2); hold on; grid on; cmap=lines(numel(eir));
  for i=1:numel(eir), plot(Dg,100*F(i,:),'-o','Color',cmap(i,:),'MarkerFaceColor',cmap(i,:)); end
  xlabel('burst duration  D  (s)'); ylabel('P(CUSUM fires) %'); ylim([0 105]);
  legend(arrayfun(@(e)sprintf('%g dBm',e),eir,'uni',0),'Location','southeast');
  title('Detection probability vs burst duration');
end
sgtitle('Interference-invariant certificate \Lambda=RSRP/SINR (linear): LR-CUSUM expected delay');
save_fig(figdir,'fig_certificate');
end

function fig_guard_band(artdir,figdir,CL)
% The layered controller's core claim: the guard CLOSES the temporal-poisoning band -- it tracks
% reactive/CHO (needs genuine risk) while pred-CHO alone rises early (poisonable). From exp122 curve.
M=rdm(artdir,'EXP122_attacker_c_curve.csv'); if isempty(M)||size(M,2)<5, return; end
D=M(:,1); figure('Color','w','Position',[80 80 760 400]); hold on; grid on;
plot(D,M(:,2),'-o','Color',CL.react,'MarkerFaceColor',CL.react);                % reactive
plot(D,M(:,3),'-s','Color',CL.cho,'MarkerFaceColor',CL.cho);                    % CHO
plot(D,M(:,4),'-^','Color',CL.pred,'MarkerFaceColor',CL.pred);                  % pred-CHO (poisonable)
plot(D,M(:,5),'-d','Color',[0.15 0.5 0.25],'LineWidth',2.2,'MarkerFaceColor',[0.15 0.5 0.25]); % guard
% shade the temporal-poisoning band (pred-CHO >= both threshold schemes +15pp)
bandIdx=find(M(:,4)>=M(:,3)+15 & M(:,4)>=M(:,2)+15);
if ~isempty(bandIdx), yl=[0 100]; a=D(min(bandIdx)); b=D(max(bandIdx));
  fill([a b b a],[yl(1) yl(1) yl(2) yl(2)],[0.8 0.15 0.15],'FaceAlpha',0.07,'EdgeColor','none');
  text((a+b)/2,92,'temporal-poisoning band','Color',[0.6 0.1 0.1],'FontSize',8,'HorizontalAlignment','center'); end
xlabel('attack burst duration  D  (s)'); ylabel('P(unintended HO) %'); ylim([0 100]);
legend({'reactive','CHO','pred-CHO (poisonable)','guard (layered)'},'Location','southeast');
title('Guard closes the temporal-poisoning band: executes only on genuine risk, prepares on forecast');
save_fig(figdir,'fig_guard_band');
end

function fig_risk_reach(artdir,figdir,CL)
% Individual risk (per-UE outage) vs population reach (total UEs affected) -- the attacker's
% strategic tradeoff across modes. Tracking: high risk, tiny reach; static/roaming: lower risk,
% wide reach that grows with density. One marker per (mode,speed,density) cell of exp124.
T=rd(artdir,'EXP124_density_speed_defaultLoad.csv'); if isempty(T), return; end
md=string(T.mode); modes=unique(md,'stable'); cols={CL.react,CL.sinr,CL.pred};
vn=T.Properties.VariableNames; if ismember('margin_pct',vn), yc='margin_pct'; cc='margin_count'; else, yc='outage_pct'; cc='outage_count'; end
figure('Color','w','Position',[80 80 720 440]); hold on; grid on;
h=gobjects(1,numel(modes));
for mi=1:numel(modes)
  k=md==modes(mi); c=cols{min(mi,3)};
  sz=30+120*(T.speed_mps(k)-min(T.speed_mps))/max(1,(max(T.speed_mps)-min(T.speed_mps)));  % size = speed
  xr=max(T.(cc)(k),0.8);                                                           % clamp for log axis
  h(mi)=scatter(xr,T.(yc)(k),sz,c,'filled','MarkerFaceAlpha',0.75,'MarkerEdgeColor','k');
end
set(gca,'XScale','log'); xlabel('population reach: attack-attributable UEs / deployment (log)');
ylabel('individual risk: per-UE attack margin %'); ylim([0 105]);
legend(h,cellstr(modes),'Location','northeast');
text(0.02,0.04,'marker size \propto UE speed','Units','normalized','FontSize',8,'Color',[0.4 0.4 0.4]);
title('Attacker tradeoff: concentrate risk (tracking) vs spread reach (static/roaming)');
save_fig(figdir,'fig_risk_reach');
end
