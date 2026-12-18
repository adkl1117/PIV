function c = piv_cfg()
% Shared paths and constants for the three modules A, B and C.
% Paths can be changed with the environment variables PIV_DATA and PIV_RESULTS.
%   c.data          course dataset FM-Lab-WS2627-Group1 (Data/, Samples/, Calibration/)
%   c.res           results root; each member writes to c.A, c.B or c.C
% Defaults are relative to the folder that contains Code_ABC/ (<root>):
%   data    <root>/data/FM-Lab-WS2627-Group1/   (with Data/, Samples/, Calibration/)
%   results <root>/Results_ABC/
here = fileparts(mfilename('fullpath'));            % <root>/Code_ABC/common
root = fileparts(fileparts(here));                  % <root>
c.data = getenv('PIV_DATA');    if isempty(c.data), c.data = fullfile(root,'data','FM-Lab-WS2627-Group1'); end
c.res  = getenv('PIV_RESULTS'); if isempty(c.res),  c.res  = fullfile(root,'Results_ABC'); end
if ~isfolder(fullfile(c.data,'Data'))
  error('piv_cfg:data', 'Course data not found in %s. Put it there or set PIV_DATA.', c.data);
end
c.data = [strrep(c.data,'\','/') '/'];
c.res  = [strrep(c.res,'\','/') '/'];
for m = 'ABC'
  d = [c.res m '/']; if ~exist(d,'dir'), mkdir(d); end
  c.(m) = d;
end

% ---- calibration adopted for all velocities (A1: circle fit to the illuminated rim, ring peak) ----
c.D_mm   = 32.15;                % cylinder diameter [mm] (worksheet)
c.D      = c.D_mm*1e-3;          % [m]
c.Dpx    = 376.9;                % cylinder diameter on the calibration image [px]
c.xc_px  = 386.9;                % cylinder centre, image column [px]
c.yc_row = 588.5;                % cylinder centre, image row [px]
c.mag    = c.D_mm/c.Dpx*1e-3;    % magnification [m/px] = 0.0853 mm/px

% ---- fluid and tracer particles (worksheet, 23.8 C) ----
c.nu = 9.17e-7; c.rho = 997.3; c.dp = 50e-6; c.rho_p = 1016; c.g = 9.81;

% ---- flume (worksheet; the width 0.60 m written on the sheet is a typo for 0.060 m) ----
c.b = 0.060;                     % channel width [m]
c.h = 0.118;                     % water depth y0 [m]; cylinder centre about 60 mm above the bed

% ---- sampling rate: f_s = 1 Hz is the group's estimate and NOT verified ----
c.fs   = 1.0;                    % [Hz]
c.frac = 0.4781;                 % f_shed/f_s = n + frac (A4: phase step, sign from vortex travel); n = 0 assumed
end
