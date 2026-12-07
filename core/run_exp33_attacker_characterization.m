function R = run_exp33_attacker_characterization(opts)
% RUN_EXP33_ATTACKER_CHARACTERIZATION  Strong adversarial temporal attacker (C11+).
% ------------------------------------------------------------------------
% Makes the attacker (a) GROUNDED and swept in strength, (b) ADVERSARIAL (energy-
% efficient: timed energy beats brute persistent per watt), (c) TEMPORAL (effect vs
% duty cycle, tuned to the L3 time constant). Architecture A1, forward trajectory.
%
% Part 1 - STRENGTH (dose-response + grounding): sweep received jammer power; for
%   each, report INR (vs thermal noise over the band) and the EIRP needed at a
%   reference range (UMi LOS), and the attack effect -- premature HO (NR persistent
%   and NR timed) and HOF (LTE timed). Establishes the STRONG regime (near-total
%   disruption) and the power/INR it takes.
% Part 2 - ADVERSARIAL EFFICIENCY: at a fixed PEAK power, compare persistent /
%   intermittent(25%) / timed on effect vs ENERGY (mean radiated power = peak x duty).
%   The timed attacker matches persistent's damage at a fraction of the energy.
% Part 3 - TEMPORAL STRUCTURE: premature vs duty cycle at fixed peak -- the L3 filter
%   integrates bursts, so there is a duty/period that maximises damage per energy.
%
%   R = run_exp33_attacker_characterization(struct('nDep',3,'nUEPerDep',20))
% ------------------------------------------------------------------------
if nargin<1, opts=struct(); end
rng(getdef(opts,'rngSeed',20261114),'twister');
cfg=config_expo1();
cfg.w2.b2ToLTE_SINR_dB=cfg.mobility.b2.sinrThreshold1_dB; cfg.w2.sectorsPerCell=1;
cfg.measurement.l3Filter.enabled=false;
% EPRE override (audit 2026-11-25): re-ground the attacker cost at a realistic
% equal-EPRE (~0.10); default keeps the historical 1% so prior runs are unchanged.
epreFrac=getdef(opts,'epreFrac',cfg.nr.referenceSignal.rsAllocationFraction);
cfg.nr.referenceSignal.rsAllocationFraction=epreFrac;
cfg.lte.referenceSignal.rsAllocationFraction=epreFrac;
nDep=getdef(opts,'nDep',3); nUE=getdef(opts,'nUEPerDep',20);
speeds=getdef(opts,'speeds_mps',[12.5 15 17.5]);
powers=getdef(opts,'powers_dBm',[-90 -80 -70 -65 -60 -55 -50 -45 -40 -30 -20 -10 0 10 23]);  % full range to +23 dBm (saturates above ~-50)
aL3=getdef(opts,'l3Coeff',0.1294); gapP=getdef(opts,'gapPeriod_s',0.080); gapDly=getdef(opts,'measDelay_s',0.006);
margin=getdef(opts,'earlyLateMargin_s',0.2); dref=getdef(opts,'refDist_m',50);
idBase=getdef(opts,'idBase',180000);

Th1=cg(cfg,{'mobility','b2','sinrThreshold1_dB'},12); Th2=cg(cfg,{'mobility','b2','sinrThreshold2_dB'},8);
Hys=cg(cfg,{'mobility','hysteresis_dB'},2); ttt=cg(cfg,{'mobility','ttt_s'},0.320);
NF=cg(cfg,{'noise','noiseFigure_dB'},7); lteBW=cg(cfg,{'noise','lteBandwidth_Hz'},18e6); fcLte=cg(cfg,{'lte','frequency_GHz'},1.8);
nC=cfg.w2.numNRcells; t=cfg.simTime.timeVector(:); N=numel(t); dt=median(diff(t));
cellLoad=cfg.w2.loadActivityFloor*ones(nC,1);
P=interrat_architecture_config(cfg,'A1'); P.admissionEnabled=false;
tCmdLead=0.020+0.050+0.010;
noiseTot=-174+NF+10*log10(lteBW);               % total thermal noise over the LTE band (dBm)
INRf=@(prx) prx-noiseTot;
PLref=32.4+21*log10(dref)+20*log10(fcLte);      % 3GPP UMi LOS path loss at dref (dB)
EIRPf=@(prx) prx+PLref;                          % EIRP needed at dref for received prx

onMs=160; periodMs=640; burst=(mod((0:N-1)'*dt, periodMs/1e3)<onMs/1e3); duty=onMs/periodMs;

fprintf('EXP-33 strong adversarial temporal attacker | A1 | %d dep x %d UEs | ref range %g m\n', nDep,nUE,dref);
fprintf('  grounding: thermal noise over LTE band %.1f dBm | UMi-LOS PL@%gm %.1f dB\n', noiseTot, dref, PLref);

% ---------- Part 1: strength sweep, ALL FIVE OUTCOMES --------------------
np=numel(powers);
prem=zeros(np,1); late=zeros(np,1); hof=zeros(np,1); rlf=zeros(np,1); pp=zeros(np,1);
Qout=P.Qout_dB; T310=P.T310_s; MTS=1.0;
% cache forward geometry (premature/late/HOF/RLF) + boundary geometry (ping-pong)
UE=cell(nDep,nUE); SRV=cell(nDep,nUE); LTEc=cell(nDep,nUE); TCL=zeros(nDep,nUE); MLT=cell(nDep,nUE);
UEb=cell(nDep,nUE); SRVb=cell(nDep,nUE); LTEb=cell(nDep,nUE);
for d=1:nDep, sp=speeds(mod(d-1,numel(speeds))+1); off=idBase+1000*d;
  for u=1:nUE, uid=off+u;
    ue=w2_build_multicell_env(cfg,w2_forward_trajectory(cfg,uid,struct('speed_mps',sp)),uid);
    [nrC,~,lteC]=w2_all_sinr_relevel(cfg,ue,cellLoad,-Inf,-Inf,-Inf); [~,sc]=max(nrC(1,:));
    UE{d,u}=struct('ue',ue,'sc',sc); SRV{d,u}=nrC(:,sc); LTEc{d,u}=lteC;
    tcl=trig(nrC(:,sc),lteC,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt); TCL(d,u)=tcl;
    m=false(N,1); if isfinite(tcl), tc=tcl+tCmdLead; m=(t>=tc)&(t<=tc+P.T304_s); end, MLT{d,u}=m;
    ueb=w2_build_multicell_env(cfg,w2_boundary_trajectory(cfg,uid+500000,struct('speed_mps',sp)),uid+500000);
    [nrCb,~,lteCb]=w2_all_sinr_relevel(cfg,ueb,cellLoad,-Inf,-Inf,-Inf); [~,scb]=max(nrCb(1,:));
    UEb{d,u}=struct('ue',ueb,'sc',scb); SRVb{d,u}=nrCb(:,scb); LTEb{d,u}=lteCb;
  end
end
% clean ping-pong baseline (power-independent) for reference
ppClean=zeros(nDep*nUE,1); k=0;
for d=1:nDep, for u=1:nUE, k=k+1;
    ppClean(k)=ping_pong_count(SRVb{d,u},SRVb{d,u},LTEb{d,u},aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt,MTS)>=1;
end, end
fprintf('\n Part 1 STRENGTH (all outcomes): power | INR | EIRP@%gm | premature%% | late%% | HOF%% | RLF%% | pingpong%%\n', dref);
for pi=1:np
    pw=powers(pi); aP=zeros(nDep*nUE,1); aL=zeros(nDep*nUE,1); aH=zeros(nDep*nUE,1); aR=zeros(nDep*nUE,1); aPP=zeros(nDep*nUE,1); k=0;
    for d=1:nDep, for u=1:nUE, k=k+1;
        ue=UE{d,u}.ue; sc=UE{d,u}.sc; servClean=SRV{d,u}; lteClean=LTEc{d,u}; tcl=TCL(d,u);
        svNRp=atkNR(cfg,ue,cellLoad,pw,true(N,1),sc);         % NR persistent
        lvLp =atkLTE(cfg,ue,cellLoad,pw,true(N,1),N);         % LTE persistent
        lvLt =atkLTE(cfg,ue,cellLoad,pw,MLT{d,u},N);          % LTE timed
        % premature (NR persistent)
        tAp=trig(svNRp,lteClean,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt);
        aP(k)=isfinite(tAp)&&isfinite(tcl)&&tAp<tcl-margin;
        % late / suppressed (LTE persistent)
        tAl=trig(servClean,lvLp,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt);
        aL(k)=(~isfinite(tAl)&&isfinite(tcl))||(isfinite(tAl)&&isfinite(tcl)&&tAl>tcl+margin);
        % HOF (LTE timed, access window)
        HOh=inter_rat_ho_procedure(t,servClean,lvLt,trig(servClean,lvLt,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt),P);
        aH(k)=ismember(HOh.outcome,{'HOF','RLF'});
        % RLF (both persistent: serving killed + target blocked -> stranded)
        tB=trig(svNRp,lvLp,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt);
        HOb=inter_rat_ho_procedure(t,svNRp,lvLp,tB,P);
        aR(k)=strcmp(HOb.outcome,'RLF')||(~isfinite(tB)&&isfinite(sustained_lt(svNRp,Qout,T310,t)));
        % ping-pong (adaptive attacker on boundary trajectory)
        ueb=UEb{d,u}.ue; scb=UEb{d,u}.sc; servb=SRVb{d,u}; lteb=LTEb{d,u};
        svJamB=atkNR(cfg,ueb,cellLoad,pw,true(N,1),scb);
        aPP(k)=ping_pong_count(svJamB,servb,lteb,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt,MTS)>=1;
    end, end
    prem(pi)=100*mean(aP); late(pi)=100*mean(aL); hof(pi)=100*mean(aH); rlf(pi)=100*mean(aR); pp(pi)=100*mean(aPP);
    fprintf('  %6.0f | %5.1f | %7.1f | %9.1f | %5.1f | %5.1f | %5.1f | %9.1f\n', pw, INRf(pw), EIRPf(pw), prem(pi),late(pi),hof(pi),rlf(pi),pp(pi));
end
fprintf('   (clean ping-pong baseline, no attack: %.1f%%)\n', 100*mean(ppClean));

% ---------- Part 2: adversarial efficiency (fixed peak) ------------------
pk=getdef(opts,'effPeak_dBm',-60);
fprintf('\n Part 2 ADVERSARIAL EFFICIENCY @ peak %g dBm:  schedule | mean duty | mean power(dBm) | premature%%\n', pk);
schedNames={'persistent','intermittent-25%','timed(window)'};
for si=1:3
    ap=zeros(nDep*nUE,1); dutyAcc=zeros(nDep*nUE,1); k=0;
    for d=1:nDep, for u=1:nUE, k=k+1;
        ue=UE{d,u}.ue; sc=UE{d,u}.sc; tcl=TCL(d,u); lteClean=LTEc{d,u};
        switch si
            case 1, m=true(N,1);
            case 2, m=burst;
            case 3, m=false(N,1); if isfinite(tcl), m=(t>=tcl-1.5)&(t<=tcl); end
        end
        dutyAcc(k)=mean(m);
        sv=atkNR(cfg,ue,cellLoad,pk,m,sc); tA=trig(sv,lteClean,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt);
        ap(k)=isfinite(tA)&&isfinite(tcl)&&tA<tcl-margin;
    end, end
    md=mean(dutyAcc); meanPw=pk+10*log10(max(md,1e-3));
    fprintf('  %-16s | %9.3f | %14.1f | %8.1f\n', schedNames{si}, md, meanPw, 100*mean(ap));
end

% ---------- Part 3: temporal structure (duty sweep) ----------------------
fprintf('\n Part 3 TEMPORAL @ peak %g dBm, period %gms:  duty%% | mean power(dBm) | premature%%\n', pk, periodMs);
dutyGrid=getdef(opts,'dutyGrid',[0.05 0.10 0.25 0.50 1.0]);
for dg=dutyGrid
    onS=dg*periodMs/1e3; mk=(mod((0:N-1)'*dt,periodMs/1e3)<onS);
    ap=zeros(nDep*nUE,1); k=0;
    for d=1:nDep, for u=1:nUE, k=k+1;
        ue=UE{d,u}.ue; sc=UE{d,u}.sc; tcl=TCL(d,u); lteClean=LTEc{d,u};
        sv=atkNR(cfg,ue,cellLoad,pk,mk,sc); tA=trig(sv,lteClean,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt);
        ap(k)=isfinite(tA)&&isfinite(tcl)&&tA<tcl-margin;
    end, end
    fprintf('  %5.0f | %14.1f | %8.1f\n', 100*dg, pk+10*log10(dg), 100*mean(ap));
end

T=table(powers(:),arrayfun(INRf,powers(:)),arrayfun(EIRPf,powers(:)),prem,late,hof,rlf,pp, ...
    'VariableNames',{'power_dBm','INR_dB','EIRP_dBm','premature','late','hof','rlf','pingpong'});
out=fullfile(fileparts(fileparts(mfilename('fullpath'))),'artifacts'); if ~exist(out,'dir'), mkdir(out); end
writetable(T,fullfile(out,'EXP33_attacker_characterization.csv'));
R=struct('T',T,'refDist_m',dref,'noiseTot_dBm',noiseTot);
fprintf(['\n Read: Part 1 gives the STRONG regime (power/INR/EIRP for near-total disruption). Part 2 shows the timed\n'...
    ' attacker matches persistent damage at much lower mean power (adversarial efficiency). Part 3 shows the duty/\n'...
    ' period that maximises damage per energy via the L3 integration. Saved EXP33_attacker_characterization.csv.\n']);
end

% ===== helpers ===========================================================
function tt=trig(serv,lte,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt)
fs=l3_filter(serv,aL3); fn=l3_filter(lte,aL3); [gn,av]=inter_rat_meas_gap(fn,t,gapP,0,gapDly);
tt=b2_event_rel19(fs,gn,Th1,Th2,Hys,t,ttt,0,0,av);
end
function sv=atkNR(cfg,ue,load,pNR,mask,sc), [~,nrA,~]=w2_all_sinr_relevel(cfg,ue,load,pNR,-Inf,-Inf,mask); sv=nrA(:,sc); end
function lv=atkLTE(cfg,ue,load,pLTE,mask,N), [~,~,~,m]=w2_all_sinr_relevel(cfg,ue,load,-Inf,-Inf,-Inf,false(N,1),pLTE,mask); lv=m.lteSINR_atk; end
function nPP=ping_pong_count(servJam,servClean,lte,aL3,gapP,gapDly,t,Th1,Th2,Hys,ttt,MTS)
fJ=l3_filter(servJam,aL3); fC=l3_filter(servClean,aL3); fn=l3_filter(lte,aL3); [gn,av]=inter_rat_meas_gap(fn,t,gapP,0,gapDly);
fJ=fJ(:); fC=fC(:); gn=gn(:); av=logical(av(:)); dt=median(diff(t)); need=max(1,round(ttt/dt));
state=1; lastHO=-Inf; nPP=0; run=0;
for i=1:numel(t)
    if state==1
        c=(fJ(i)+Hys<Th1)&(gn(i)-Hys>Th2)&av(i);
        if c, run=run+1; else, run=0; end
        if run>=need, if t(i)-lastHO<MTS, nPP=nPP+1; end, lastHO=t(i); state=2; run=0; end
    else
        c=fC(i)-Hys>Th1;
        if c, run=run+1; else, run=0; end
        if run>=need, if t(i)-lastHO<MTS, nPP=nPP+1; end, lastHO=t(i); state=1; run=0; end
    end
end
end
function tt=sustained_lt(x,thr,dwell,t)
x=x(:); tt=Inf; dt=median(diff(t)); need=max(1,round(dwell/dt)); run=0;
for n=1:numel(t), if x(n)<thr, run=run+1; else, run=0; end, if run>=need, tt=t(n); return; end, end
end
function v=cg(s,path,d), v=d; cur=s; for k=1:numel(path), if isstruct(cur)&&isfield(cur,path{k}), cur=cur.(path{k}); else, return; end, end, if isnumeric(cur)&&isscalar(cur), v=cur; end, end
function v=getdef(s,f,d), if isfield(s,f)&&~isempty(s.(f)), v=s.(f); else, v=d; end, end
