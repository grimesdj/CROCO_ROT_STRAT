function result = build_rs_croco_case(cfg)
%BUILD_RS_CROCO_CASE Build a CROCO NBQ/short-crested-wave case from a ROT/STRAT ROMS grid.
%
% USAGE
%   result = build_rs_croco_case();
%   result = build_rs_croco_case(cfg);
%
% INPUT FILES (default names are relative to the MATLAB working directory)
%   ISTE_grd5_5km.nc  - uploaded ROMS grid
%   cppdefs.h         - uploaded CROCO RIP/NBQ configuration
%   cppdefs_dev.h     - developer definitions (copied unchanged)
%
% OUTPUTS
%   RS_CROCO/croco_grd_RS.nc
%   RS_CROCO/croco_RS.in
%   RS_CROCO/cppdefs_RS.h
%   RS_CROCO/cppdefs_dev_RS.h
%   RS_CROCO/RS_CROCO_grid_check.png
%   RS_CROCO/rs_croco_case_metadata.mat
%   RS_CROCO/README_RS_CROCO.txt
%
% GRID DESIGN
%   * 1 km alongshore physical period, 2 m spacing, NS_PERIODIC.
%   * CROCO RHO dimensions include two periodic halo rows: eta_rho=Ly/dy+2.
%   * dx=1.25 m for x >= -100 m (surf zone); smooth cubic transition to
%     dx=5 m by x=-500 m; dx=5 m farther offshore.
%   * The original profile is truncated at the 17 m isobath. The new offshore
%     flat pad is 2 peak-period wavelengths, calculated from linear dispersion
%     at 17 m depth (rather than copying the old ~588 m, 28 m-deep pad).
%
% IMPORTANT MODEL CONFIGURATION NOTES
%   * The supplied cppdefs.h selects RIP, NBQ, WAVE_MAKER, spectral and
%     directional spreading, NS_PERIODIC, OBC_WEST/OBC_SPECIFIED_WEST,
%     ANA_BRY and ANA_INITIAL. This script adds an application-specific
%     #undef ANA_GRID so CROCO reads the generated grid file instead of
%     constructing the idealized RIP grid analytically.
%   * With ANA_BRY and the CROCO wave maker, a separate croco_bry.nc is not
%     needed for the standard FLASH_RIP-style setup. The western boundary is
%     analytically specified and the wave maker generates the incident waves.
%   * ANA_INITIAL means this script does NOT invent a possibly incompatible
%     croco_ini.nc. Set the stratified initial condition in the applicable
%     CROCO analytic initial-condition routine. The uploaded cppdefs.h has
%     IB09_STRATIF commented out; see README_RS_CROCO.txt.
%   * N is a compile-time CROCO parameter (typically in param.h). The default
%     target is 15 levels to match Grimes & Feddersen (2021), but your
%     compiled N must be changed/verified separately.
%
% Uses MATLAB NetCDF functions (ncread, nccreate, ncwrite, ncwriteatt).

if nargin < 1 || isempty(cfg)
    cfg = default_config();
else
    cfg = merge_defaults(cfg, default_config());
end

if ~isfile(cfg.sourceGrid)
    error('Source grid not found: %s', cfg.sourceGrid);
end
if ~isfolder(cfg.outputDir)
    mkdir(cfg.outputDir);
end

fprintf('Reading source grid: %s\n', cfg.sourceGrid);
G = read_source_grid(cfg.sourceGrid);

% The source bathymetry is nominally longshore uniform. Use its middle row.
jmid = round(size(G.h,1)/2);
xsrc = double(G.x_rho(jmid,:));
hsrc = double(G.h(jmid,:));
[xsrc, order] = sort(xsrc(:).');
hsrc = hsrc(order);
if any(diff(xsrc) <= 0)
    error('Source x_rho is not strictly increasing after sorting.');
end
hRep = repmat(hsrc,size(G.h,1),1);
if max(abs(double(G.h(:))-hRep(:))) > cfg.sourceBathyUniformTolerance
    warning('Source bathymetry varies alongshore; middle row is used for the new uniform-y grid.');
end

% Estimate the original deep offshore plateau only for metadata/diagnostics.
hmax = max(hsrc);
flatIdx = find(abs(hsrc-hmax) <= cfg.offshoreFlatTolerance,1,'last');
if isempty(flatIdx) || flatIdx < 2
    flatLengthDetected = NaN;
else
    flatLengthDetected = xsrc(flatIdx)-xsrc(1);
end

% Offshore pad set to two wavelengths at peak period and target depth.
if isempty(cfg.offshorePadLength)
    lambdaPeak = linear_wavelength(cfg.Tp,cfg.offshoreDepth,cfg.gravity);
    flatLength = cfg.offshorePadWavelengths*lambdaPeak;
    % make flat portion >= 2 wavelength
    requiredPadLength = cfg.offshorePadWavelengths * lambdaPeak;
    % Keep offshore dx EXACTLY equal to dxShelf.
    nPad = ceil(requiredPadLength/cfg.dxShelf);
    flatLength = nPad * cfg.dxShelf;
else
    flatLength = cfg.offshorePadLength;
end

% Interpolate x at the target offshore isobath.
ix = find(hsrc(1:end-1) >= cfg.offshoreDepth & hsrc(2:end) < cfg.offshoreDepth,1,'first');
if isempty(ix)
    error('Requested offshoreDepth %.2f m is not crossed by the supplied bathymetry.',cfg.offshoreDepth);
end
xCut = xsrc(ix) + (cfg.offshoreDepth-hsrc(ix))* ...
       (xsrc(ix+1)-xsrc(ix))/(hsrc(ix+1)-hsrc(ix));
xShore = xsrc(end);
xOffshore = xCut-flatLength;

% $$$ % Construct new stretched x coordinates from shore to offshore.
% $$$ xNew = make_stretched_x(xOffshore,xShore,cfg);
% $$$ % Include the 17 m isobath as an exact grid point so the pad joins the
% $$$ % retained bathymetric profile without an ambiguous nearest-cell cutoff.
% $$$ xNew = unique(sort([xNew(:); xCut])).';

xNew = make_rs_xgrid(xOffshore,xCut,xShore,cfg);

% Verify cross-shore spacing.
dx = diff(xNew);

fprintf('\nCross-shore grid verification:\n');
fprintf('  Number of rho points: %d\n',numel(xNew));
fprintf('  Minimum dx: %.4f m\n',min(dx));
fprintf('  Maximum dx: %.4f m\n',max(dx));
fprintf('  Offshore pad length: %.3f m\n',xCut-xOffshore);

if any(dx < 0.95*min(cfg.dxSurf,cfg.dxShelf))
    error('Unexpectedly small grid interval detected.');
end

% Retain original bathymetry shoreward of the 17 m crossing; flatten offshore.
hNew = interp1(xsrc,hsrc,xNew,'pchip');
hNew(xNew <= xCut) = cfg.offshoreDepth;
hNew = max(hNew,cfg.minimumDepth);

if abs(cfg.Ly/cfg.dy-round(cfg.Ly/cfg.dy)) > 1e-10
    error('Ly/dy must be an integer for this periodic grid builder.');
end
Mm = round(cfg.Ly/cfg.dy);
Neta = Mm+2;                         % two halo rows for periodic CROCO grid
Nxi = numel(xNew);
yNew = ((0:Neta-1)-(Neta-1)/2)*cfg.dy;  % interior rows span exactly Ly

% Cartesian C-grid point locations; x/h are constant alongshore.
[xrho,yrho] = meshgrid(xNew,yNew);
hrho = repmat(hNew,Neta,1);
maskRho = ones(Neta,Nxi);           % open-water idealized domain; WET_DRY handles shoreline

xu1 = 0.5*(xNew(1:end-1)+xNew(2:end));
[xu,yu] = meshgrid(xu1,yNew);
yv1 = 0.5*(yNew(1:end-1)+yNew(2:end));
[xv,yv] = meshgrid(xNew,yv1);
[xpsi,ypsi] = meshgrid(xu1,yv1);

% Curvilinear metrics for this Cartesian grid.
dx = diff(xNew);
dxRho = [dx(1),0.5*(dx(1:end-1)+dx(2:end)),dx(end)];
pm = repmat(1./dxRho,Neta,1);
pn = ones(Neta,Nxi)./cfg.dy;
dndx = zeros(Neta,Nxi);
dmde = zeros(Neta,Nxi);
angle = zeros(Neta,Nxi);
f0 = cfg.coriolis;
if ~isempty(G.f)
    f0 = median(double(G.f(:)),'omitnan');
end
f = f0.*ones(Neta,Nxi);

% Keep lon/lat metadata for interoperability. spherical='F' means CROCO
% uses x/y in metres for dynamics and metrics.
Re = 6371000;
lonRho = xrho/Re*180/pi; latRho = yrho/Re*180/pi;
lonU = xu/Re*180/pi;     latU = yu/Re*180/pi;
lonV = xv/Re*180/pi;     latV = yv/Re*180/pi;
lonPsi = xpsi/Re*180/pi; latPsi = ypsi/Re*180/pi;

% Write grid file.
if ~exist(cfg.outputDir,'dir'), eval(['!mkdir -p ',cfg.outputDir]), end
gridFile = fullfile(cfg.outputDir,cfg.gridFile);
if isfile(gridFile), delete(gridFile); end
write_croco_grid(gridFile,xrho,yrho,hrho,maskRho, ...
    xu,yu,xv,yv,xpsi,ypsi,pm,pn,dndx,dmde,angle,f, ...
    lonRho,latRho,lonU,latU,lonV,latV,lonPsi,latPsi, ...
    cfg.Ly,xShore-xOffshore);

% Write a minimal CROCO run file based on the supplied run-file conventions.
inputFile = fullfile(cfg.outputDir,cfg.inputFile);
write_croco_in(inputFile,cfg);

% Copy CPP settings, then disable ANA_GRID so the grid: keyword is honored.
cppOut = fullfile(cfg.outputDir,cfg.cppdefsOutput);
if isfile(cfg.cppdefsSource)
    txt = fileread(cfg.cppdefsSource);
    txt = patch_cppdefs_for_file_grid(txt);
    fid = fopen(cppOut,'w');
    if fid < 0, error('Cannot write %s',cppOut); end
    fwrite(fid,txt,'char'); fclose(fid);
else
    warning('CPP source not found (%s); no modified cppdefs.h was written.',cfg.cppdefsSource);
end
cppDevOut = fullfile(cfg.outputDir,cfg.cppdefsDevOutput);
if isfile(cfg.cppdefsDevSource)
    copyfile(cfg.cppdefsDevSource,cppDevOut);
end

plotFile = fullfile(cfg.outputDir,cfg.plotFile);
make_grid_plot(plotFile,xNew,hNew,dx,yNew,cfg,xCut,flatLength);

meta = struct();
meta.sourceGrid = cfg.sourceGrid;
meta.gridFile = gridFile;
meta.inputFile = inputFile;
meta.cppdefsFile = cppOut;
meta.Nxi = Nxi;
meta.NetaRho = Neta;
meta.MmInterior = Mm;
meta.Lx = xShore-xOffshore;
meta.Ly = cfg.Ly;
meta.dxMin = min(dx);
meta.dxMax = max(dx);
meta.dy = cfg.dy;
meta.xCutAtOffshoreDepth = xCut;
meta.xOffshore = xOffshore;
meta.offshoreDepth = cfg.offshoreDepth;
meta.flatLengthDetectedOriginal = flatLengthDetected;
meta.peakWavelengthAtPadDepth = lambdaPeak;
meta.offshorePadWavelengths = cfg.offshorePadWavelengths;
meta.flatLengthUsed = flatLength;
meta.waveHsBoundary = cfg.waveHsBoundary;
meta.waveAmplitude = sqrt(cfg.waveHsBoundary/8);
meta.Tp = cfg.Tp;
meta.meanDirection = cfg.meanDirection;
meta.directionalSpread = cfg.directionalSpread;
meta.gamma = cfg.gamma;
meta.NverticalTarget = cfg.Nvertical;
meta.initialStratificationTarget = cfg.initialStratification;
save(fullfile(cfg.outputDir,'rs_croco_case_metadata.mat'),'meta','cfg');
write_readme(fullfile(cfg.outputDir,'README_RS_CROCO.txt'),cfg,meta,flatLengthDetected);

result = meta;
fprintf('\nCreated CROCO case in: %s\n',cfg.outputDir);
fprintf('Grid: xi_rho=%d, eta_rho=%d (Mm interior=%d)\n',Nxi,Neta,Mm);
fprintf('Domain: Lx=%.1f m, Ly=%.1f m; dx=%.2f..%.2f m; dy=%.2f m\n', ...
    meta.Lx,meta.Ly,meta.dxMin,meta.dxMax,cfg.dy);
fprintf('Offshore pad: %.1f m at %.2f m depth\n',flatLength,cfg.offshoreDepth);
fprintf('Waves: Hs at wavemaker=%.3f m, Tp=%.2f s, spread=%.1f deg, gamma=%.2f\n', ...
    cfg.waveHsBoundary,cfg.Tp,cfg.directionalSpread,cfg.gamma);
end

function cfg = default_config()
cfg.sourceGrid = 'ISTE_grd5_5km.nc';
cfg.outputDir = 'RS_CROCO';
cfg.gridFile = 'croco_grd_RS.nc';
cfg.inputFile = 'croco_RS.in';
cfg.cppdefsSource = 'cppdefs.h';
cfg.cppdefsDevSource = 'cppdefs_dev.h';
cfg.cppdefsOutput = 'cppdefs_RS.h';
cfg.cppdefsDevOutput = 'cppdefs_dev_RS.h';
cfg.plotFile = 'RS_CROCO_grid_check.png';

% Grid controls.
cfg.Ly = 1000.0;
cfg.dy = 2.0;
cfg.dxSurf = 1.25;
cfg.dxShelf = 5.0;
cfg.surfzoneOffshoreX = -100.0;
cfg.rampOffshoreX = -500.0;
cfg.offshoreDepth = 17.0;
cfg.offshorePadWavelengths = 2.0;
cfg.offshorePadLength = [];         % [] computes 2*lambda(Tp,h=offshoreDepth)
cfg.offshoreFlatTolerance = 0.02;
cfg.minimumDepth = 0.10;
cfg.sourceBathyUniformTolerance = 1e-5;
cfg.coriolis = 7.726222872520127e-5;
cfg.gravity = 9.81;

% Wave maker. CROCO uses amp = sqrt(Hs/8); this is Hs at the wavemaker,
% not the target significant wave height at the breaker line.
cfg.waveHsBoundary = 1.0;
cfg.Tp = 10.0;
cfg.meanDirection = 0.0;
cfg.directionalSpread = 10.0;
cfg.gamma = 3.3;

% Run controls: short first run, then increase after a stability test.
cfg.NTIMES = 400000;
cfg.dt = 0.02;
cfg.NDTFAST = 10;
cfg.NINFO = 100;
cfg.NDTNBQ = 1;
cfg.CSOUND_NBQ = 100.0;
cfg.VISC2_NBQ = 0.01;
cfg.Nvertical = 15;                % compile-time N in param.h must match
cfg.thetaS = 0;
cfg.thetaB = 0;
cfg.Hc = 1.0e16;% 
cfg.initialStratification = 0.25;   % target dT/dz [degC/m]; set in ANA_INITIAL routine

% Output intervals are time steps in this input-file format.
cfg.historyInterval = 5000;
cfg.averageInterval = 1500;
cfg.restartInterval = 50000;

% Retain the uploaded model's EOS/drag defaults; reconcile these with the
% desired Grimes & Feddersen (2021) thermodynamics before production runs.
cfg.rho0 = 1024.4;
cfg.R0   = 30.0;
cfg.T0   = 0.0;
cfg.S0   = 0.0;
cfg.TCOEF = 0.28;
cfg.SCOEF = 0.0;
cfg.RDRG  = 0.0;
cfg.RDRG2 = 0.0;
cfg.Zob   = 1.0e-5;
cfg.CdbMin = 1.0e-5;
cfg.CdbMax = 1.0e-2;
cfg.VISC2  = 0.0;
cfg.VISC4  = 0.0;
cfg.TNU2   = 0.075;
end

function cfg = merge_defaults(cfg,defaults)
names = fieldnames(defaults);
for k=1:numel(names)
    if ~isfield(cfg,names{k}) || isempty(cfg.(names{k}))
        cfg.(names{k}) = defaults.(names{k});
    end
end
end

function G = read_source_grid(file)
info = ncinfo(file);
G.h = orient2d(ncread(file,'h'),dim_length(info,'eta_rho'),dim_length(info,'xi_rho'));
G.x_rho = orient2d(ncread(file,'x_rho'),size(G.h,1),size(G.h,2));
G.y_rho = orient2d(ncread(file,'y_rho'),size(G.h,1),size(G.h,2));
G.f = [];
if any(strcmp({info.Variables.Name},'f'))
    G.f = ncread(file,'f');
end
end

function n = dim_length(info,name)
i = find(strcmp({info.Dimensions.Name},name),1);
if isempty(i), error('NetCDF dimension %s not found.',name); end
n = info.Dimensions(i).Length;
end

function A = orient2d(A,n1,n2)
A = squeeze(A);
if isequal(size(A),[n1 n2])
    return
elseif isequal(size(A),[n2 n1])
    A = A.';
else
    error('Unexpected NetCDF array size %s; expected %d x %d.',mat2str(size(A)),n1,n2);
end
end

function lambda = linear_wavelength(T,h,g)
% Solve omega^2 = g*k*tanh(k*h) by bisection.
omega = 2*pi/T;
fun = @(k) g*k.*tanh(k*h)-omega^2;
klo = 0;
khi = max(omega^2/g,omega/sqrt(g*h))*10;
while fun(khi) < 0
    khi = 2*khi;
end
for it = 1:100
    kmid = 0.5*(klo+khi);
    if fun(kmid) > 0, khi = kmid; else, klo = kmid; end
end
k = 0.5*(klo+khi);
lambda = 2*pi/k;
end


function x = make_rs_xgrid(xOffshore,xCut,xShore,cfg)
%MAKE_RS_XGRID Construct smoothly graded cross-shore grid.
%
% Segments:
% 1. Offshore pad: constant spacing near dxShelf.
% 2. Offshore shelf: constant spacing near dxShelf.
% 3. Smooth transition from dxShelf to dxSurf.
% 4. Surf zone: constant spacing near dxSurf.
%
% All segment endpoints are exact. No shortened endpoint cells.
xRamp = cfg.rampOffshoreX;
xSurf = cfg.surfzoneOffshoreX;

% Check segment ordering.
if ~(xOffshore < xCut && xCut < xRamp && ...
        xRamp < xSurf && xSurf < xShore)
    error('Invalid cross-shore segment ordering.');
end

% ---------------------------------------------------------
% 1. Offshore pad: exactly two peak wavelengths.
% ---------------------------------------------------------
xPad = uniform_segment(xOffshore,xCut,cfg.dxShelf);

% ---------------------------------------------------------
% 2. Shelf: 17 m cutoff to start of spacing ramp.
% ---------------------------------------------------------
xShelf = uniform_segment(xCut,xRamp,cfg.dxShelf);

% ---------------------------------------------------------
% 3. Smooth spacing transition.
% Cubic smoothstep: dxShelf -> dxSurf.
% ---------------------------------------------------------
xTransition = graded_segment(xRamp,xSurf, ...
    cfg.dxShelf,cfg.dxSurf);

% ---------------------------------------------------------
% 4. Surf zone.
% ---------------------------------------------------------
xSurfZone = uniform_segment(xSurf,xShore,cfg.dxSurf);

% Combine segments without duplicating endpoints.
x = [xPad, ...
     xShelf(2:end), ...
     xTransition(2:end), ...
     xSurfZone(2:end)];

% Numerical and monotonicity checks.
if any(diff(x) <= 0)
    error('Cross-shore grid is not strictly increasing.');
end

end


function x = uniform_segment(x0,x1,targetDx)
% Uniform grid with exact endpoints and approximately targetDx spacing.
n = max(1,round((x1-x0)/targetDx));
x = linspace(x0,x1,n+1);
end


function x = graded_segment(x0,x1,dx0,dx1)
% Smoothly transition grid spacing from dx0 to dx1.
%
% The interval widths are evaluated at segment midpoints and
% normalized to make the segment endpoints exact.
L = x1-x0;
meanDx = 0.5*(dx0+dx1);
n = max(2,round(L/meanDx));
s = ((1:n)-0.5)/n;

% Cubic smoothstep.
smooth = s.^2 .* (3-2*s);

% Desired local spacing.
d = dx0-(dx0-dx1).*smooth;

% Normalize to enforce exact segment length.
d = d * (L/sum(d));
x = [x0, x0+cumsum(d)];

% Remove accumulated floating-point endpoint error.
x(end) = x1;

end

% $$$ function x = make_stretched_x(xOffshore,xShore,cfg)
% $$$ % Backward marching anchors 1.25 m spacing at the shoreline and surf zone.
% $$$ xx = xShore;
% $$$ maxIter = 2e6;
% $$$ while xx(end) > xOffshore+1e-10
% $$$     xnow = xx(end);
% $$$     if xnow >= cfg.surfzoneOffshoreX
% $$$         dxnow = cfg.dxSurf;
% $$$     elseif xnow <= cfg.rampOffshoreX
% $$$         dxnow = cfg.dxShelf;
% $$$     else
% $$$         s = (xnow-cfg.rampOffshoreX)/(cfg.surfzoneOffshoreX-cfg.rampOffshoreX);
% $$$         s = min(1,max(0,s));
% $$$         smooth = s*s*(3-2*s);
% $$$         dxnow = cfg.dxShelf-(cfg.dxShelf-cfg.dxSurf)*smooth;
% $$$     end
% $$$     xnext = max(xOffshore,xnow-dxnow);
% $$$     if xnext >= xnow, error('Grid generation stalled; check dx controls.'); end
% $$$     xx(end+1) = xnext; %#ok<AGROW>
% $$$     if numel(xx)>maxIter, error('Too many points; check grid settings.'); end
% $$$ end
% $$$ x = fliplr(xx);
% $$$ x(1) = xOffshore;
% $$$ x(end) = xShore;
% $$$ if any(diff(x)<=0), error('Generated cross-shore coordinates are not increasing.'); end
% $$$ end

function write_croco_grid(file,xr,yr,h,mask,xu,yu,xv,yv,xp,yp,pm,pn,dndx,dmde,angle,f, ...
                          lonr,latr,lonu,latu,lonv,latv,lonp,latp,Ly,Lx)
[Neta,Nxi] = size(xr);
NetaU=Neta; NxiU=Nxi-1;
NetaV=Neta-1; NxiV=Nxi;
NetaP=Neta-1; NxiP=Nxi-1;

% First variable creates the NetCDF file and shared dimensions.
putvar(file,'xl',Lx,{'one',1},'double','domain length in XI','meter',true);
putvar(file,'el',Ly,{'one',1},'double','domain length in ETA','meter',false);
putvar(file,'spherical','F',{'one',1},'char','Grid type logical switch','',false);
putvar(file,'depthmin',int16(floor(min(h(:)))),{'one',1},'int16','minimum depth','meter',false);
putvar(file,'depthmax',int16(ceil(max(h(:)))),{'one',1},'int16','maximum depth','meter',false);
putvar(file,'hraw',reshape(h,[1 Neta Nxi]),{'bath',1,'eta_rho',Neta,'xi_rho',Nxi},'double','Raw bathymetry','meter',false);
putvar(file,'h',h,{'eta_rho',Neta,'xi_rho',Nxi},'double','Final bathymetry at RHO-points','meter',false);

% RHO coordinates and metrics.
putvar(file,'x_rho',xr,{'eta_rho',Neta,'xi_rho',Nxi},'double','x-location of RHO-points','meter',false);
putvar(file,'y_rho',yr,{'eta_rho',Neta,'xi_rho',Nxi},'double','y-location of RHO-points','meter',false);
putvar(file,'lon_rho',lonr,{'eta_rho',Neta,'xi_rho',Nxi},'double','longitude of RHO-points','degree_east',false);
putvar(file,'lat_rho',latr,{'eta_rho',Neta,'xi_rho',Nxi},'double','latitude of RHO-points','degree_north',false);
putvar(file,'pm',pm,{'eta_rho',Neta,'xi_rho',Nxi},'double','curvilinear coordinate metric in XI','meter-1',false);
putvar(file,'pn',pn,{'eta_rho',Neta,'xi_rho',Nxi},'double','curvilinear coordinate metric in ETA','meter-1',false);
putvar(file,'dndx',dndx,{'eta_rho',Neta,'xi_rho',Nxi},'double','ETA-metric derivative in XI','',false);
putvar(file,'dmde',dmde,{'eta_rho',Neta,'xi_rho',Nxi},'double','XI-metric derivative in ETA','',false);
putvar(file,'angle',angle,{'eta_rho',Neta,'xi_rho',Nxi},'double','angle between XI-axis and east','degree',false);
putvar(file,'f',f,{'eta_rho',Neta,'xi_rho',Nxi},'double','Coriolis parameter','second-1',false);
putvar(file,'mask_rho',mask,{'eta_rho',Neta,'xi_rho',Nxi},'double','mask on RHO-points','',false);

% U points.
putvar(file,'x_u',xu,{'eta_u',NetaU,'xi_u',NxiU},'double','x-location of U-points','meter',false);
putvar(file,'y_u',yu,{'eta_u',NetaU,'xi_u',NxiU},'double','y-location of U-points','meter',false);
putvar(file,'lon_u',lonu,{'eta_u',NetaU,'xi_u',NxiU},'double','longitude of U-points','degree_east',false);
putvar(file,'lat_u',latu,{'eta_u',NetaU,'xi_u',NxiU},'double','latitude of U-points','degree_north',false);
putvar(file,'mask_u',ones(NetaU,NxiU),{'eta_u',NetaU,'xi_u',NxiU},'double','mask on U-points','',false);

% V points.
putvar(file,'x_v',xv,{'eta_v',NetaV,'xi_v',NxiV},'double','x-location of V-points','meter',false);
putvar(file,'y_v',yv,{'eta_v',NetaV,'xi_v',NxiV},'double','y-location of V-points','meter',false);
putvar(file,'lon_v',lonv,{'eta_v',NetaV,'xi_v',NxiV},'double','longitude of V-points','degree_east',false);
putvar(file,'lat_v',latv,{'eta_v',NetaV,'xi_v',NxiV},'double','latitude of V-points','degree_north',false);
putvar(file,'mask_v',ones(NetaV,NxiV),{'eta_v',NetaV,'xi_v',NxiV},'double','mask on V-points','',false);

% PSI points.
putvar(file,'x_psi',xp,{'eta_psi',NetaP,'xi_psi',NxiP},'double','x-location of PSI-points','meter',false);
putvar(file,'y_psi',yp,{'eta_psi',NetaP,'xi_psi',NxiP},'double','y-location of PSI-points','meter',false);
putvar(file,'lon_psi',lonp,{'eta_psi',NetaP,'xi_psi',NxiP},'double','longitude of PSI-points','degree_east',false);
putvar(file,'lat_psi',latp,{'eta_psi',NetaP,'xi_psi',NxiP},'double','latitude of PSI-points','degree_north',false);
putvar(file,'mask_psi',ones(NetaP,NxiP),{'eta_psi',NetaP,'xi_psi',NxiP},'double','mask on PSI-points','',false);

% Keep optional grid factors used by some ROMS/CROCO setups.
putvar(file,'visc_factor',ones(Neta,Nxi),{'eta_rho',Neta,'xi_rho',Nxi},'double','horizontal viscosity factor','',false);
putvar(file,'diff_factor',ones(Neta,Nxi),{'eta_rho',Neta,'xi_rho',Nxi},'double','horizontal diffusion factor','',false);

ncwriteatt(file,'/','type','ROMS/CROCO GRID file');
ncwriteatt(file,'/','gridid','RS_CROCO');
ncwriteatt(file,'/','title','RS CROCO NBQ short-crested wave grid');
ncwriteatt(file,'/','history',['Created by build_rs_croco_case.m on ' datestr(now,31)]);
ncwriteatt(file,'/','periodic_eta','True; physical domain excludes two RHO halo rows');
end

function putvar(file,name,data,dims,datatype,longname,units,isFirst)
args = {'Dimensions',dims,'Datatype',datatype};
if isFirst
    args = [args {'Format','netcdf4_classic'}]; %#ok<AGROW>
end
nccreate(file,name,args{:});
ncwrite(file,name,data);
if ~isempty(longname), ncwriteatt(file,name,'long_name',longname); end
if ~isempty(units), ncwriteatt(file,name,'units',units); end
end

function txt = patch_cppdefs_for_file_grid(txt)
% The RIP branch in the supplied cppdefs.h sets ANA_GRID unless BISCA is used.
% Appending this override makes the runtime grid: filename input active.
marker = '#include "cppdefs_dev.h"';
patch = sprintf('\n/* RS case: read the generated CROCO grid from croco.in */\n#ifdef RIP\n# undef ANA_GRID\n#endif\n\n');
if contains(txt,marker)
    txt = strrep(txt,marker,[patch marker]);
else
    txt = [txt patch];
end
end

function write_croco_in(file,cfg)
amp = sqrt(cfg.waveHsBoundary/8.0);
fid=fopen(file,'w');
if fid<0, error('Cannot write %s',file); end
c=onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,'title:\n        RS stratified inner-shelf exchange - NBQ wave resolving\n\n');
fprintf(fid,'time_stepping: NTIMES   dt[sec]  NDTFAST  NINFO\n');
fprintf(fid,'               %d    %.6g      %d       %d\n',cfg.NTIMES,cfg.dt,cfg.NDTFAST,cfg.NINFO);
fprintf(fid,'time_stepping_nbq: NDTNBQ    CSOUND_NBQ    VISC2_NBQ\n');
fprintf(fid,'                     %d         %.6g          %.6g\n\n',cfg.NDTNBQ,cfg.CSOUND_NBQ,cfg.VISC2_NBQ);
fprintf(fid,'S-coord: THETA_S,   THETA_B,    Hc (m)\n');
fprintf(fid,'         %.6g       %.6g      %.6g\n\n',cfg.thetaS,cfg.thetaB,cfg.Hc);
fprintf(fid,'grid:  filename\n                          %s\n\n',cfg.gridFile);
fprintf(fid,'initial: NRREC  filename\n         0\n                          croco_ini.nc   ! ANA_INITIAL is enabled in cppdefs_RS.h\n\n');
fprintf(fid,'restart:          NRST, NRPFRST / filename\n                 %d   -1\n                          croco_rst.nc\n\n',cfg.restartInterval);
fprintf(fid,'history: LDEFHIS, NWRT, NRPFHIS / filename\n            T     %d        0\n                          croco_his.nc\n\n',cfg.historyInterval);
fprintf(fid,'averages: NTSAVG, NAVG, NRPFAVG / filename\n            1     %d         0\n                          croco_avg.nc\n\n',cfg.averageInterval);
fprintf(fid,'wave_maker: amp [m], prd [s], ang [deg], ang spread [deg], gamma\n');
fprintf(fid,'            %.8g   %.6g   %.6g   %.6g   %.6g\n\n',amp,cfg.Tp,cfg.meanDirection,cfg.directionalSpread,cfg.gamma);
fprintf(fid,'primary_history_fields: zeta UBAR VBAR U V wrtT(1:NT)\n');
fprintf(fid,'                         T    T    T    T T   2*T\n');
fprintf(fid,'primary_averages: zeta UBAR VBAR U V wrtT(1:NT)\n');
fprintf(fid,'                    T    T    T    T T   2*T\n');
fprintf(fid,'auxiliary_history_fields: rho Omega W Akv Akt Aks Visc3d Diff3d HBL HBBL Bostr Wstr Ustr Vstr Shfl rsw rlw lat sen Hm HEL BIOL\n');
fprintf(fid,'                           F   F     T F   T   F   F      F       F   F    T     F    F    F    F    F   F   F   F   F   F   F\n');
fprintf(fid,'auxiliary_averages: rho Omega W Akv Akt Aks Visc3d Diff3d HBL HBBL Bostr Wstr Ustr Vstr Shfl rsw rlw lat sen Hm HEL BIOL\n');
fprintf(fid,'                     F   F     T T   T   F   F      F       F   F    T     F    F    F    F    F   F   F   F   F   F   F\n');
fprintf(fid,'gls_history_fields: TKE GLS Lscale\n                       T   T   T\n');
fprintf(fid,'gls_averages: TKE GLS Lscale\n                 T   T   T\n\n');
fprintf(fid,'rho0:\n      %.8g\n\n',cfg.rho0);
fprintf(fid,'bottom_drag: RDRG(m/s), RDRG2, Zob [m], Cdb_min, Cdb_max\n');
fprintf(fid,'             %.8g  %.8g  %.8g  %.8g  %.8g\n\n',cfg.RDRG,cfg.RDRG2,cfg.Zob,cfg.CdbMin,cfg.CdbMax);
fprintf(fid,'gamma2:\n        1.0\n\n');
fprintf(fid,'lin_EOS_cff: R0, T0 [Celsius], S0 [PSU], TCOEF, SCOEF\n');
fprintf(fid,'             %.8g  %.8g  %.8g  %.8g  %.8g\n\n',cfg.R0,cfg.T0,cfg.S0,cfg.TCOEF,cfg.SCOEF);
fprintf(fid,'lateral_visc: VISC2, VISC4 [m^2/sec]\n              %.8g  %.8g\n\n',cfg.VISC2,cfg.VISC4);
fprintf(fid,'tracer_diff2: TNU2(1:NT) [m^2/sec]\n              2*%.8g\n\n',cfg.TNU2);
fprintf(fid,'stations: LDEFSTA, NSTA, NRPFSTA / inpname, hisname\n');
fprintf(fid,'          F      0      0\n');
fprintf(fid,'                   stations.in\n                   stations.nc\n');
fprintf(fid,'station_fields: Grdvar Temp Salt Rho Vel\n                  T     T    F    T   T\n');
end

function make_grid_plot(file,x,h,dx,y,cfg,xCut,flatLengthUsed)
fig=figure('Visible','off','Color','w','Position',[100 100 1000 700]);
subplot(2,1,1);
plot(x,-h,'k-','LineWidth',1.4); hold on;
xline(xCut,'r--','17 m cutoff');
xline(cfg.surfzoneOffshoreX,'b:','surf-zone edge');
xline(cfg.rampOffshoreX,'b-.','end of dx ramp');
grid on;
xlabel('Cross-shore $x$','interpreter','latex'); ylabel('Bed elevation $z_b=-h$ (m)','interpreter','latex');
title(sprintf('RS CROCO bathymetry: pad %.1f m = %.1f wavelengths at %.1f m',flatLengthUsed,cfg.offshorePadWavelengths,cfg.offshoreDepth));
subplot(2,1,2);
xmid = 0.5*(x(1:end-1)+x(2:end));
plot(xmid,diff(x),'b-','LineWidth',1.2);
hold on;
xline(xCut,'r--','17 m cutoff');
xline(cfg.rampOffshoreX,'k--','Ramp start');
xline(cfg.surfzoneOffshoreX,'b--','Surf-zone edge');
yline(cfg.dxShelf,'k:');
yline(cfg.dxSurf,'k:');
grid on;
xlabel('Cross-shore $x$ (m)','interpreter','latex');
ylabel('Local $\Delta x$ (m)','interpreter','latex');

title(sprintf('Alongshore Ly=%.0f m, dy=%.2f m', cfg.Ly,cfg.dy));
% $$$ plot(0.5*(x(1:end-1)+x(2:end)),dx,'b-','LineWidth',1.2); hold on;
% $$$ yline(cfg.dxSurf,'k:'); yline(cfg.dxShelf,'k--');
% $$$ grid on;
% $$$ xlabel('Cross-shore x (m)'); ylabel('Local dx (m)');
% $$$ title(sprintf('Alongshore Ly=%.0f m, dy=%.1f m, eta_rho=%d',cfg.Ly,cfg.dy,numel(y)));
exportgraphics(fig,file,'Resolution',150); close(fig);
end

function write_readme(file,cfg,m,flatDetected)
fid=fopen(file,'w'); if fid<0, error('Cannot write %s',file); end
c=onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,'RS CROCO NBQ case generated by build_rs_croco_case.m\n');
fprintf(fid,'=====================================================\n\n');
fprintf(fid,'Generated grid: %s\n',cfg.gridFile);
fprintf(fid,'Generated run input: %s\n',cfg.inputFile);
fprintf(fid,'Generated CPP definitions: %s\n\n',cfg.cppdefsOutput);
fprintf(fid,'GRID TRANSFORM\n--------------\n');
fprintf(fid,'Source grid: %s\n',cfg.sourceGrid);
fprintf(fid,'Original deep offshore pad detected (metadata only): %.2f m\n',flatDetected);
fprintf(fid,'Target offshore depth: %.2f m\n',cfg.offshoreDepth);
fprintf(fid,'Peak period: %.2f s; linear wavelength at pad depth: %.2f m\n',cfg.Tp,m.peakWavelengthAtPadDepth);
fprintf(fid,'New offshore pad length: %.2f m (%.2f peak wavelengths)\n',m.flatLengthUsed,cfg.offshorePadWavelengths);
fprintf(fid,'New x domain: [%.2f, 0] m, Lx=%.2f m\n',m.xOffshore,m.Lx);
fprintf(fid,'Alongshore periodic physical length: %.2f m; dy=%.2f m\n',m.Ly,cfg.dy);
fprintf(fid,'RHO dimensions xi x eta: %d x %d (Mm interior=%d)\n',m.Nxi,m.NetaRho,m.MmInterior);
fprintf(fid,'dx range: %.3f to %.3f m\n\n',m.dxMin,m.dxMax);
fprintf(fid,'CROSS-SHORE GRID STRETCHING\n--------------------------\n');
fprintf(fid,'dx=%.2f m for x >= %.1f m; smooth cubic ramp to %.2f m by x=%.1f m; %.2f m offshore.\n\n', ...
    cfg.dxSurf,cfg.surfzoneOffshoreX,cfg.dxShelf,cfg.rampOffshoreX,cfg.dxShelf);
fprintf(fid,'WAVE MAKER\n----------\n');
fprintf(fid,'Hs at offshore wavemaker = %.3f m; amplitude parameter sqrt(Hs/8) = %.6f m\n',cfg.waveHsBoundary,m.waveAmplitude);
fprintf(fid,'Tp=%.3f s; mean direction=%.2f deg; directional spread=%.2f deg; JONSWAP gamma=%.2f\n\n', ...
    cfg.Tp,cfg.meanDirection,cfg.directionalSpread,cfg.gamma);
fprintf(fid,'IMPORTANT: CROCO documentation defines the wavemaker amp parameter as sqrt(Hs/8).\n');
fprintf(fid,'This is the offshore Hs at the wavemaker, not the breaker-line Hs in Grimes & Feddersen (2021).\n');
fprintf(fid,'Calibrate offshore Hs so the simulated Hs near the desired breaking location matches the paper.\n\n');
fprintf(fid,'BOUNDARIES AND OTHER INPUT FILES\n---------------------------------\n');
fprintf(fid,'The copied CPP options retain NS_PERIODIC, OBC_WEST, OBC_SPECIFIED_WEST, FRC_BRY, ANA_BRY,\n');
fprintf(fid,'WAVE_MAKER, WAVE_MAKER_SPECTRUM and WAVE_MAKER_DSPREAD. The script appends #undef ANA_GRID\n');
fprintf(fid,'so the grid: entry in croco.in is used. With ANA_BRY plus the wave maker, no external\n');
fprintf(fid,'croco_bry.nc or SWAN boundary spectrum file is required for the FLASH_RIP-style west boundary.\n');
fprintf(fid,'The input file retains an initial: entry, but ANA_INITIAL is enabled; the file name is a\n');
fprintf(fid,'placeholder unless you switch to file-based initialization. No croco_ini.nc is generated.\n\n');
fprintf(fid,'STRATIFICATION / INITIAL CONDITION\n-----------------------------------\n');
fprintf(fid,'The requested target initial temperature gradient is dT/dz=%.4f degC/m.\n',cfg.initialStratification);
fprintf(fid,'This script does NOT silently create an initial-condition file or modify CROCO Fortran physics.\n');
fprintf(fid,'Your uploaded cppdefs.h has IB09_STRATIF commented out. Confirm the implementation in your\n');
fprintf(fid,'CROCO ana_initial.h (or associated initial-condition routine), enable/adapt it, and make sure\n');
fprintf(fid,'it uses the desired gradient. Otherwise the run may start with an unstratified field.\n\n');
fprintf(fid,'VERTICAL LEVEL COUNT\n--------------------\n');
fprintf(fid,'Target N=%d (Grimes & Feddersen 2021 used 15 terrain-following levels).\n',cfg.Nvertical);
fprintf(fid,'In this CROCO branch N is set at compile time (typically param.h); update/verify it there.\n');
fprintf(fid,'The number of levels in the executable must match any analytic initial-condition routine.\n\n');
fprintf(fid,'TIME STEPPING\n-------------\n');
fprintf(fid,'Initial smoke-test setup: NTIMES=%d, dt=%.4g s (%.2f hours).\n',cfg.NTIMES,cfg.dt,cfg.NTIMES*cfg.dt/3600);
fprintf(fid,'Do not jump immediately to a 24-48 h production run. First inspect NBQ/CFL diagnostics and\n');
fprintf(fid,'confirm stable waves, breaking, and vorticity. A 48 h run at this dt would require 8.64e6 steps.\n\n');
fprintf(fid,'EOS NOTE\n--------\n');
fprintf(fid,'The generated croco.in retains rho0/R0/T0/TCOEF values from the uploaded run file.\n');
fprintf(fid,'These differ from the published Grimes & Feddersen (2021) linear-EOS values; verify the\n');
fprintf(fid,'meaning of these fields in your exact CROCO source before interpreting stratification.\n');
fprintf(fid,'The manuscript used rho_ref=1027 kg/m3, T_ref=20 degC, alpha=1.7e-4 degC-1.\n\n');
fprintf(fid,'CROCO VERSION / INPUT WARNINGS\n------------------------------\n');
fprintf(fid,'The uploaded croco.out reported several unrecognized legacy diagnostic keywords. This generated\n');
fprintf(fid,'croco.in omits those extra diagnostics to keep to the core input keywords used by the run file.\n');
fprintf(fid,'Check the first new croco.out: it should report the generated grid file and wave_maker settings.\n');
fprintf(fid,'If it still says "Unrecognized keyword: grid", confirm cppdefs_RS.h was used and ANA_GRID is\n');
fprintf(fid,'undefined in the preprocessed CPP output.\n');
end
