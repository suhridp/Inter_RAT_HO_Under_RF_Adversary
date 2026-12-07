function mask = crs_re_mask(centerFrequency_Hz, numRB, physicalCellId)
% CRS_RE_MASK  LTE port-0 CRS resource-element locations.
% One slot's two port-0 CRS-bearing OFDM symbols are represented:
% normal-CP symbols l=0 and l=4. TS 36.211 6.10.1.2 gives
% v=0 for port 0 at l=0 and v=3 for port 0 at l=4, with
% k=6m+(v+v_shift) mod 6 and v_shift=PCI mod 6.
% Thus the two symbols have complementary subcarrier offsets. For 100 RB,
% this yields 200 RE per symbol, 400 total. This is a resource mask,
% not a CRS waveform.
if nargin<3 || isempty(physicalCellId), physicalCellId=0; end
validateattributes(centerFrequency_Hz,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(numRB,{'numeric'},{'scalar','integer','positive'});
validateattributes(physicalCellId,{'numeric'},{'scalar','integer','>=',0,'<=',503});
deltaF=15e3;
nSC=12*numRB;
vShift=mod(physicalCellId,6);
symbols=[0;4];
vBySymbol=[0;3]; % port-0 v term from TS 36.211 6.10.1.2
% Each CRS-bearing symbol has one RE in every six subcarriers.
kAll=(0:nSC-1).';
kKeep=mod(kAll,6)==mod(vShift+vBySymbol(1),6);
nF=nnz(kKeep);
assert(nF==2*numRB,'Unexpected port-0 CRS RE count per symbol.');
allFreq=zeros(nF*numel(symbols),1);
allK=zeros(nF*numel(symbols),1);
for q=1:numel(symbols)
    kq=(0:nSC-1).';
    keepQ=mod(kq,6)==mod(vShift+vBySymbol(q),6);
    kQ=kq(keepQ);
    idx=(q-1)*nF+(1:nF);
    allK(idx)=kQ;
    allFreq(idx)=centerFrequency_Hz+(kQ-(nSC-1)/2)*deltaF;
end
mask=struct();
mask.rat='E-UTRA';
mask.signal='CRS_port0';
mask.frequency_Hz=allFreq;
mask.subcarrierIndex=allK;
mask.ofdmSymbol=kron(symbols,ones(nF,1));
mask.vBySymbol=vBySymbol;
mask.slot=zeros(nF*numel(symbols),1);
mask.deltaF_Hz=deltaF;
mask.nRE=numel(mask.frequency_Hz);
mask.pci=physicalCellId;
mask.vShift=vShift;
mask.isWaveformLevel=false;
mask.definition='port-0 CRS, normal CP, symbols 0 and 4; v=0/3 respectively; v_shift=PCI mod 6';
end
