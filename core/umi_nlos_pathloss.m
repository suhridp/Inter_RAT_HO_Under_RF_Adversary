function PL_dB = umi_nlos_pathloss(d2D_m, fc_GHz, hBS_m, hUT_m, hE_m)
% UMI_NLOS_PATHLOSS  TR 38.901 UMi Street-Canyon NLOS path loss.
%   PL_NLOS = max( PL_LOS , PL'_NLOS )
%   PL'_NLOS = 35.3*log10(d3D) + 22.4 + 21.3*log10(fc) - 0.3*(hUT - 1.5)
% Valid 10 m <= d2D <= 5 km, hUT 1.5-22.5 m (TR 38.901 Table 7.4.1-1).
% [D] 3GPP-derived implementation. Path loss only (no shadowing/fading/gains).
if nargin<5||isempty(hE_m), hE_m=1.0; end
validateattributes(d2D_m,{'numeric'},{'real','finite','positive'});
d3D_m=sqrt(d2D_m.^2+(hBS_m-hUT_m).^2);
PL_los=umi_los_pathloss(d2D_m,fc_GHz,hBS_m,hUT_m,hE_m);
PL_nlos_p=35.3.*log10(d3D_m)+22.4+21.3.*log10(fc_GHz)-0.3.*(hUT_m-1.5);
PL_dB=max(PL_los,PL_nlos_p);
end
