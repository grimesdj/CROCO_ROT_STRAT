clear all
close all
% -----------------------------------------
%% Build ROT-STRAT Grids & Input files
% -----------------------------------------
cfg = struct();
cfg.sourceGrid = '~/backwash_ISTE/ISTE_grd5_5km.nc';
cfg.outputDir  = 'RS_CROCO';

% Based on Treillou's CROCO input files from IB09:
cfg.cppdefsSource    = '~/git/crocoIB09/Input_files/Idealized/IB09_3D_TRC/cppdefs.h';
cfg.cppdefsDevSource = '~/git/crocoIB09/Input_files/Idealized/IB09_3D_TRC/cppdefs_dev.h';

% Geometry:
cfg.Ly = 1000;                    % periodic physical alongshore length [m]
cfg.dy = 1.25;                    % alongshore spacing [m]
cfg.offshoreDepth = 17;           % offshore flat pad depth [m]
cfg.offshorePadWavelengths = 2;   % pad length = two peak wavelengths
cfg.dxSurf  = 1.25;               % near-surf-zone dx [m]
cfg.dxShelf = 5;                  % inner-shelf/offshore dx [m]
cfg.surfzoneOffshoreX = -200;     % retain 1.25 m spacing shoreward of here
cfg.rampOffshoreX = -500;         % smooth transition completed by here

% Vertical (sigma) coord & stratification:
cfg.Nvertical = 15;                % compile-time N in param.h must match
cfg.thetaS = 4.5;% Treillou used 4.5, 3, and 1e16
cfg.thetaB = 3.0;
cfg.Hc     = 3.5;
cfg.initialStratification = 0.25;   % target dT/dz [degC/m]; set in ANA_INITIAL routine

% Wave case:
cfg.Tp = 10;                      % peak period [s]
cfg.waveHsBoundary = 1.0;         % wave height [m]
cfg.meanDirection = 0.0;          % wave direction [deg]
cfg.directionalSpread = 10.0;     % directional spread [deg]
cfg.gamma = 3.3;                  % peakedness parameter [~]

result = build_rs_croco_case(cfg)
