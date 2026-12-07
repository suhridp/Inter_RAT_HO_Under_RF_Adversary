function mask = sss_re_mask(centerFrequency_Hz, ssbSCS_Hz, ssbCenterOffset_Hz)
% SSS_RE_MASK  Frequency locations for the 127 NR SSS resource elements.
% The SSS occupies 127 contiguous subcarriers in one OFDM symbol.
% This mask is a frequency/time resource description, not an SSS waveform.
if nargin<3 || isempty(ssbCenterOffset_Hz), ssbCenterOffset_Hz=0; end
validateattributes(centerFrequency_Hz,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(ssbSCS_Hz,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(ssbCenterOffset_Hz,{'numeric'},{'scalar','real','finite'});
k=(-63:63).';
f=centerFrequency_Hz + ssbCenterOffset_Hz + k*ssbSCS_Hz;
mask=struct();
mask.rat='NR';
mask.signal='SSS';
mask.frequency_Hz=f;
mask.subcarrierIndex=k;
mask.ofdmSymbol=0;
mask.slot=NaN;
mask.deltaF_Hz=ssbSCS_Hz;
mask.nRE=numel(f);
mask.isWaveformLevel=false;
mask.definition='127 contiguous SSS subcarriers in one SSB OFDM symbol';
end
