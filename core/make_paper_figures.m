function make_paper_figures(outdir)
% MAKE_PAPER_FIGURES  Generate the five manuscript figures from the validated
% results, saving each as .fig / .png / .pdf. Data are hard-coded from the
% executed runs (exp74/48/71/75/79); edit a value here only if a run is re-done.
%   make_paper_figures            % saves into ./figures
%   make_paper_figures('mydir')
% ------------------------------------------------------------------------
if nargin<1 || isempty(outdir), outdir='figures'; end
% Resolve to an ABSOLUTE path so it can't collide with a 'figures' folder
% elsewhere on the MATLAB path (which made exist(...,'dir') skip mkdir before).
if ~(ispc && numel(outdir)>1 && outdir(2)==':') && ~(~ispc && startsWith(outdir,'/'))
    outdir = fullfile(pwd, outdir);
end
warning('off','MATLAB:MKDIR:DirectoryExists');
[ok,msg] = mkdir(outdir);
if ~ok, error('make_paper_figures:mkdir','cannot create %s: %s',outdir,msg); end
fprintf('Writing figures to %s\n', outdir);
set(groot,'defaultAxesFontSize',11,'defaultLineLineWidth',1.6);
% Force a WHITE (paper) theme regardless of the MATLAB desktop theme (the dark
% desktop theme otherwise exports figures with a black axes background).
set(groot,'defaultFigureColor','w','defaultAxesColor','w', ...
    'defaultAxesXColor','k','defaultAxesYColor','k','defaultAxesGridColor',[.8 .8 .8], ...
    'defaultTextColor','k','defaultAxesBox','on');

% ---- Fig 1: EPRE severity (exp74, shadow 0 dB) --------------------------
epre=[1 2 5 8 10]; reactive=[66.9 12.9 0.2 0 0]; integrated=[16.7 2.3 0 0 0];
f=figure('Color','w','Name','fig1_epre');
plot(epre,reactive,'-o','DisplayName','reactive'); hold on;
plot(epre,integrated,'--s','DisplayName','integrated defence');
grid on; xlabel('reference-signal EPRE (%)'); ylabel('escape-denial RLF (%)');
title('EPRE severity (exp74)'); legend('Location','northeast'); xlim([0.5 10.5]); ylim([-2 80]);
savefig_all(f,fullfile(outdir,'fig1_epre'));

% ---- Fig 2: RLF 2x2 (exp48, 1% EPRE) with CIs ---------------------------
lab={'clean/clean','serv-only','tgt-only','both'};
val=[0 0 64.9 100]; lo=[0 0 59.2 100]; hi=[0 0 70.6 100];
f=figure('Color','w','Name','fig2_2x2');
b=bar(val,'FaceColor',[.3 .5 .8]); hold on;
errorbar(1:4,val,val-lo,hi-val,'k','linestyle','none','LineWidth',1.1,'CapSize',8);
set(gca,'XTick',1:4,'XTickLabel',lab); grid on; ylabel('RLF (%)'); ylim([0 110]);
title('RLF 2\times2 (exp48, 1% EPRE)');
savefig_all(f,fullfile(outdir,'fig2_2x2'));

% ---- Fig 3: prediction does not defend (exp71), grouped bar + CIs -------
arms={'clean','atk-react','atk-pred','atk-def'};
prem=[0 51 51 6.7]; premlo=[0 45 45.2 4]; premhi=[0 56.7 56.6 9.8];
rlf =[16.9 68.3 68.3 16.9]; rlflo=[11.8 61.5 61.3 12.1]; rlfhi=[22.5 75.2 75 22.5];
Y=[prem;rlf]';                       % 4 arms x 2 series
f=figure('Color','w','Name','fig3_pred');
b=bar(Y); hold on; grid on;
b(1).FaceColor=[.85 .4 .3]; b(2).FaceColor=[.3 .5 .8];
ctr1=get_xend(b(1),1:4); ctr2=get_xend(b(2),1:4);
errorbar(ctr1,prem,prem-premlo,premhi-prem,'k','linestyle','none','CapSize',6);
errorbar(ctr2,rlf, rlf-rlflo, rlfhi-rlf, 'k','linestyle','none','CapSize',6);
set(gca,'XTick',1:4,'XTickLabel',arms); ylabel('rate (%)'); ylim([0 82]);
legend({'premature %','escape RLF %'},'Location','northwest');
title('Prediction does not move failure rates (exp71)');
savefig_all(f,fullfile(outdir,'fig3_pred'));

% ---- Fig 4: spatial-diversity boundary (exp75) with CIs -----------------
sep=[10 25 50 100 200]; rlfs=[63.5 58 41.8 27.3 19.7];
slo=[57.2 51.8 36.3 22.2 15.5]; shi=[69.3 64.2 47.7 32.5 23.8]; ref=65.3;
f=figure('Color','w','Name','fig4_sep');
errorbar(sep,rlfs,rlfs-slo,shi-rlfs,'-o','Color',[.2 .4 .7],'CapSize',6,'DisplayName','multi-target'); hold on;
yline(ref,'--','single-target ref','Color',[.5 .5 .5],'DisplayName','single-target ref');
grid on; xlabel('alternate-cell separation (m)'); ylabel('multi-target RLF (%)');
title('Spatial-diversity boundary (exp75)'); xlim([0 210]); ylim([10 72]); legend('Location','northeast');
savefig_all(f,fullfile(outdir,'fig4_sep'));

% ---- Fig 5: frequency-diversity frontier (exp79) ------------------------
bw=[2 5 10 15 20]; M3=[100 100 0 0 0]; M6=[100 100 100 0 0]; single=[0 0 0 0 0];
f=figure('Color','w','Name','fig5_fdt');
plot(bw,M3,'-o','DisplayName','M=3 sub-bands'); hold on;
plot(bw,M6,'--s','DisplayName','M=6 sub-bands');
plot(bw,single,':^','DisplayName','single-band');
grid on; xlabel('jammer bandwidth (MHz)'); ylabel('escape available (% UEs)');
title('Frequency-diversity frontier (exp79)'); xlim([1 21]); ylim([-5 108]);
legend('Location','southwest');
savefig_all(f,fullfile(outdir,'fig5_fdt'));

% ---- Fig 6: attacker dose-response vs EIRP@50m (exp33, 10% EPRE) --------
eirp=[-16.8 -6.8 3.2 8.2 13.2 18.2 23.2 28.2 33.2 43.2 53.2 63.2 73.2 83.2 96.2];
prem6=[0.8 20.8 81.7 95 100 100 100 100 100 100 100 100 100 100 100];
late6=[0 17.5 90.8 100 100 100 100 100 100 100 100 100 100 100 100];
hof6 =[0 0 4.2 20 35.8 39.2 40.8 40.8 40.8 40.8 40.8 40.8 40.8 40.8 40.8];
rlf6 =[0 0 67.5 96.7 100 100 100 100 100 100 100 100 100 100 100];
pp6  =[73.3 91.7 99.2 100 100 100 100 100 100 100 100 100 100 100 100];
f=figure('Color','w','Name','fig6_doseresp');
plot(eirp,prem6,'-o','DisplayName','premature'); hold on;
plot(eirp,late6,'-s','DisplayName','late/suppressed');
plot(eirp,hof6,'-^','DisplayName','HOF');
plot(eirp,rlf6,'-d','DisplayName','RLF');
plot(eirp,pp6,'-v','DisplayName','ping-pong');
grid on; xlabel('attacker EIRP at 50 m (dBm)'); ylabel('outcome rate (%)');
title('Attacker dose-response (exp33, 10% EPRE)'); legend('Location','southeast'); ylim([-3 108]);
xline(8.2,'--',{'strong','regime'},'Color',[.5 .5 .5]);
savefig_all(f,fullfile(outdir,'fig6_doseresp'));

% ---- Fig 7: escape denial by stage, stacked (exp72) ---------------------
% columns: suppressed, access-fail, RLF, success ; rows: reactive, integrated
S=[34.2 0 65.8 0; 7.5 0 15.0 77.5];
f=figure('Color','w','Name','fig7_stages');
b=bar(S,'stacked'); grid on;
set(gca,'XTickLabel',{'reactive','integrated'}); ylabel('UEs (%)'); ylim([0 105]);
legend({'suppressed','access-fail','RLF','success'},'Location','eastoutside');
title('Escape denial by stage (exp72)');
savefig_all(f,fullfile(outdir,'fig7_stages'));

% ---- Fig 8: RSRP-invariance bound (exp56) -------------------------------
bias=[-5 -3 -2 -1 0 1 2 3 5]; rlf8=[31.2 32 34.5 36.2 38.2 41 45.5 50.2 59.7];
rlo8=[26 26.3 28.7 30.5 32.2 35 38.7 42.8 53.4]; rhi8=[36.8 38.3 40.6 42.2 44.3 47.3 52.2 57.5 66.2];
f=figure('Color','w','Name','fig8_rsrpbound');
patch([-2 2 2 -2],[0 0 70 70],[.90 .95 .90],'EdgeColor','none','DisplayName','\pm2 dB tolerance'); hold on;
errorbar(bias,rlf8,rlf8-rlo8,rhi8-rlf8,'-o','Color',[.2 .4 .7],'CapSize',6,'DisplayName','RA-BRAHC RLF');
yline(64,'--','reactive','Color',[.6 .3 .3],'DisplayName','reactive');
grid on; xlabel('injected RSRP bias on jammed target (dB)'); ylabel('RLF (%)');
title('RSRP-invariance keystone bound (exp56)'); ylim([20 70]); legend('Location','northwest');
savefig_all(f,fullfile(outdir,'fig8_rsrpbound'));

% ---- Fig 9: alignment not power (exp33 duty sweep, 10% EPRE) -------------
duty=[5 10 25 50 100]; prem9=[0 35.8 85.8 95.8 100]; meanp=[-73 -70 -66 -63 -60];
f=figure('Color','w','Name','fig9_duty');
yyaxis left;  plot(duty,prem9,'-o'); ylabel('premature HO (%)'); ylim([-3 108]);
yyaxis right; plot(duty,meanp,'--s'); ylabel('mean radiated power (dBm)');
grid on; xlabel('jammer duty cycle (%)');
title('Alignment, not power (exp33): low-duty timed attack \approx persistent');
savefig_all(f,fullfile(outdir,'fig9_duty'));

% ---- Fig 10: ping-pong defence levers (exp51) ---------------------------
cfgn={'B2+MTS1','B2+MTS2','B2+MTS3','B2+Hys4','B2+Hys6','B1+MTS1','B1+MTS3'};
cyc=[15.47 8.32 5.21 7.49 2.10 1.80 0.68];
f=figure('Color','w','Name','fig10_pplevers');
b=bar(cyc,'FaceColor',[.5 .4 .7]); grid on;
set(gca,'XTick',1:numel(cyc),'XTickLabel',cfgn); xtickangle(25);
ylabel('completed ping-pong (cyc/UE)'); title('Ping-pong defence levers (exp51)');
yline(1,':','defends (<1)','Color',[.3 .5 .3]);
savefig_all(f,fullfile(outdir,'fig10_pplevers'));

% ---- Fig 11: benign-congestion false intervention (exp62) ---------------
cong=[0 5 10 15 20 25]; reactR=[16 16 16 16 20 46]; fullR=[16 16 16 16 26 65];
f=figure('Color','w','Name','fig11_congestion');
plot(cong,reactR,'-o','DisplayName','reactive'); hold on;
plot(cong,fullR,'--s','DisplayName','full RA-BRAHC');
grid on; xlabel('benign congestion (SINR drop, dB)'); ylabel('RLF (%)');
title('Do-no-harm under congestion (exp62, no attacker)'); legend('Location','northwest'); ylim([0 70]);
xline(15,':','realistic limit','Color',[.5 .5 .5]);
savefig_all(f,fullfile(outdir,'fig11_congestion'));

% ---- Fig 12: GRU timing benefit, bounded (exp59) ------------------------
dlt=[0.1 0.3 0.6 1.0 1.5 2.0];
gru=[55.2 82.5 85 87.9 90.9 92.8]; rule=[55.2 74.8 70.9 82.3 88 91]; react=[18.2 45.5 71.6 82.7 88.4 91.2];
f=figure('Color','w','Name','fig12_gru');
plot(dlt,gru,'-o','DisplayName','GRU'); hold on;
plot(dlt,rule,'--s','DisplayName','simple rule');
plot(dlt,react,':^','DisplayName','reactive');
grid on; xlabel('attacker timing uncertainty \pm\delta (s)'); ylabel('handover success (%)');
title('GRU benefit is bounded and conditional (exp59)'); legend('Location','southeast'); ylim([10 100]);
savefig_all(f,fullfile(outdir,'fig12_gru'));

% ---- Fig 13: broadband/all-cell limit (exp81) ---------------------------
reach=[0 1 2 3 4]; rlf13=[0 0 0 0 69.3]; cid13=[100 100 100 100 100];
f=figure('Color','w','Name','fig13_broadband');
yyaxis left;  plot(reach,rlf13,'-o'); ylabel('defended RLF (%)'); ylim([-3 85]);
yyaxis right; plot(reach,cid13,'--s'); ylabel('CID detection (%)'); ylim([0 105]);
grid on; xlabel('candidate cells covered by attacker (of K=4)'); xticks(0:4);
title('Broadband limit (exp81): RLF rises only at all-cell; detection stays 100%');
savefig_all(f,fullfile(outdir,'fig13_broadband'));

% ---- Fig 14: CID operating curve, FPR vs threshold (exp83) --------------
tau=0.30:0.05:1.00;
fpr15=[1 1 1 1 1 0.56 0.25 0.12 0 0 0 0 0 0 0];
fpr20=[1 1 1 1 1 1 0.62 0.44 0.19 0.06 0.06 0.06 0.06 0 0];
fpr25=[1 1 1 1 1 0.94 0.62 0.31 0.06 0.06 0 0 0 0 0];
f=figure('Color','w','Name','fig14_cid_roc');
plot(tau,fpr15*100,'-o','DisplayName','FPR @15 dB cong.'); hold on;
plot(tau,fpr20*100,'--s','DisplayName','FPR @20 dB');
plot(tau,fpr25*100,':^','DisplayName','FPR @25 dB');
yline(100,'-','TPR = 100% (all \tau)','Color',[.2 .6 .2],'LineWidth',1.2,'LabelVerticalAlignment','bottom');
xline(0.8,'--','operating \tau=0.8','Color',[.5 .5 .5]);
grid on; xlabel('decision threshold \tau'); ylabel('rate (%)'); ylim([-3 108]);
title('CID operating curve (exp83): TPR=100%, FPR\rightarrow0 as \tau rises');
legend('Location','northeast');
savefig_all(f,fullfile(outdir,'fig14_cid_roc'));

fprintf('Saved 14 figures (.fig/.png/.pdf) to %s\n',outdir);
end

% ---- helpers ------------------------------------------------------------
function c=get_xend(bh,idx)
% x-centers of grouped bars; XEndPoints on R2019b+, else fall back.
try, c=bh.XEndPoints; catch, c=idx + (bh.XOffset); end
c=c(:)';
end
function savefig_all(f,base)
% ensure the parent folder exists right before writing (belt and braces)
p=fileparts(base); if ~isempty(p) && ~isfolder(p), mkdir(p); end
set(f,'Color','w'); set(findall(f,'type','axes'),'Color','w');   % enforce white before export
try, savefig(f,[base '.fig']); catch e1, warning('.fig failed for %s: %s',base,e1.message); end
try
    if exist('exportgraphics','file')==2 || exist('exportgraphics','builtin')==5
        exportgraphics(f,[base '.png'],'Resolution',200,'BackgroundColor','white');
        exportgraphics(f,[base '.pdf'],'ContentType','vector','BackgroundColor','white');
    else
        print(f,[base '.png'],'-dpng','-r200'); print(f,[base '.pdf'],'-dpdf');
    end
catch e2
    try, saveas(f,[base '.png']); saveas(f,[base '.pdf']); %#ok fallback
    catch e3, warning('png/pdf failed for %s: %s / %s',base,e2.message,e3.message); end
end
end
