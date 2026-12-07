function test_b2_v4_quantity_selection()
% Focused Version 4 B2 test: RSRP baseline + SINR comparison + mixed quantities.

cfg.mobility.b2.servingTriggerQuantity = 'RSRP';
cfg.mobility.b2.neighbourTriggerQuantity = 'RSRP';
cfg.mobility.b2.triggerQuantity = 'SINR'; % legacy field must not override V4 fields
cfg.mobility.b2.hysteresis_dB = 2;
cfg.mobility.b2.offsetFrequency_dB = 0;
cfg.mobility.b2.offsetCell_dB = 0;
cfg.mobility.b2.threshold1_RRCvalue = 75; % NR: 75 - 156 = -81 dBm
cfg.mobility.b2.threshold2_RRCvalue = 50; % E-UTRA: 50 - 140 = -90 dBm
cfg.mobility.b2.threshold1_dBm = cfg.mobility.b2.threshold1_RRCvalue - 156;
cfg.mobility.b2.threshold2_dBm = cfg.mobility.b2.threshold2_RRCvalue - 140;
cfg.mobility.b2.sinrThreshold1_dB = 12;
cfg.mobility.b2.sinrThreshold2_dB = 8;

f.nr.rsrp_dBm = [-83.1; -83.0; -80];
f.lte.rsrp_dBm = [-87; -87; -89];
f.nr.sinr_dB = [5; 5; 5];
f.lte.sinr_dB = [20; 20; 20];

% RSRP B2: serving must be < -83 dBm; target must be > -88 dBm.
got = b2_entry_condition(cfg,f);
expected = [true; false; false];
assert(isequal(got,expected),'RSRP baseline boundary test failed.');

% SINR comparison arm: NR < 10 dB and LTE > 10 dB.
cfgSinr = cfg;
cfgSinr.mobility.b2.servingTriggerQuantity = 'SINR';
cfgSinr.mobility.b2.neighbourTriggerQuantity = 'SINR';
gotSinr = b2_entry_condition(cfgSinr,f);
assert(all(gotSinr),'SINR comparison arm failed.');

% Independently configured quantities are supported (NR RSRP, LTE SINR).
cfgMixed = cfg;
cfgMixed.mobility.b2.neighbourTriggerQuantity = 'SINR';
gotMixed = b2_entry_condition(cfgMixed,f);
assert(isequal(gotMixed,[true; false; false]),'Mixed-quantity B2 test failed.');

assert(cfg.mobility.b2.threshold1_dBm == -81 && cfg.mobility.b2.threshold2_dBm == -90, ...
    'RRC threshold mapping failed.');
fprintf('PASS: Version 4 RSRP B2, RRC threshold mapping, SINR comparison and independent quantity selection.\n');
end
