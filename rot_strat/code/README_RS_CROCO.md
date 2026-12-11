# ROT-STRAT CROCO grid/setup generator

## Files

- `build_iste_croco_case.m` — MATLAB function that reads `ISTE_grd5_5km.nc` and writes a reduced, wave-resolving CROCO grid plus a starter `croco.in` and application CPP header.
- `ISTE_grd5_5km.nc` — source ROMS grid (must be in the current MATLAB folder, or set `cfg.sourceGrid`).
- `cppdefs.h`, `cppdefs_dev.h` — CROCO headers used as templates (must be in the current MATLAB folder, or set their paths in `cfg`).

## Run

```matlab
cfg = struct();
cfg.sourceGrid = 'ISTE_grd5_5km.nc';
cfg.outputDir = 'ISTE_CROCO';

% Requested geometry and wave case:
cfg.Ly = 1000;                    % periodic physical alongshore length [m]
cfg.dy = 2;                       % alongshore spacing [m]
cfg.offshoreDepth = 17;           % offshore flat pad depth [m]
cfg.Tp = 10;                      % peak period [s]
cfg.offshorePadWavelengths = 2;   % pad length = two peak wavelengths
cfg.dxSurf = 1.25;                 % near-surf-zone dx [m]
cfg.dxShelf = 5;                  % inner-shelf/offshore dx [m]
cfg.surfzoneOffshoreX = -100;     % retain 1.25 m spacing shoreward of here
cfg.rampOffshoreX = -500;         % smooth transition completed by here

result = build_iste_croco_case(cfg);
```

or simply:

```matlab
result = build_iste_croco_case();
```

## Grid construction

The script takes the middle alongshore row of the supplied grid (the source bathymetry is expected to be longshore-uniform), locates the 17 m isobath, removes the original deeper offshore region, and places a flat 17 m-deep pad offshore of that isobath. The new pad length is calculated from the linear dispersion relation

`omega^2 = g*k*tanh(k*h)`

using `h = 17 m` and `T = Tp`; its default length is `2*lambda`. For `Tp=10 s`, `h=17 m`, and `g=9.81 m s^-2`, `lambda` is approximately 114.36 m and the pad is approximately 228.72 m.

The cross-shore grid is 1.25 m at `x >= -100 m`, transitions smoothly (cubic smoothstep) between `x=-500 m` and `x=-100 m`, and is 5 m farther offshore. The 17 m contour is explicitly inserted as a grid point.

The new alongshore grid has a 1000 m physical period at 2 m spacing. It has 500 physical RHO rows plus two periodic halo rows (502 total RHO rows); verify this convention against the exact CROCO branch and FLASH_RIP grid generator before production runs.

## Generated files

The default output directory `ISTE_CROCO/` contains:

- `croco_grd_ISTE.nc` — CROCO/ROMS C-grid metrics and bathymetry.
- `croco_ISTE.in` — starter runtime input, including the NBQ and wave-maker controls.
- `cppdefs_ISTE.h` — copy of the supplied CPP header with `ANA_GRID` undefined so the runtime grid file is used.
- `cppdefs_dev_ISTE.h` — copy of the supplied developer header.
- `ISTE_CROCO_grid_check.png` — bathymetry and cross-shore spacing plot.
- `iste_croco_case_metadata.mat` — dimensions, extents, wavelength, pad length, and parameters.
- `README_ISTE_CROCO.txt` — case-specific notes.

## Important: input and boundary conditions are not fully automatic

The supplied RIP CPP branch uses `ANA_INITIAL` and `ANA_BRY`. The generated starter CPP file leaves those switches in place and only disables `ANA_GRID`. Consequently:

- The grid is read from `croco_grd_ISTE.nc`.
- The west boundary remains the branch's analytic NBQ/wave-maker boundary; a separate SWAN spectral boundary file is not part of this wave-resolving setup.
- The `initial:` filename in `croco_ISTE.in` is a placeholder while `ANA_INITIAL` is enabled. This script does **not** generate `croco_ini.nc` or change the CROCO analytic initial-condition routine.
- The uploaded header has `IB09_STRATIF` commented out. The desired linear temperature stratification must therefore be explicitly enabled/implemented in the analytic initial-condition routine, or the case must be switched to file-based initialization and a CROCO-version-compatible initial NetCDF file generated.

Before a production run, also verify the CROCO compile-time vertical level count `N` (the manuscript used 15), the exact west-boundary/wave-maker behavior in your branch, time step limits for NBQ, and the temperature equation-of-state coefficients. The uploaded `croco.in` EOS coefficients are not the Grimes & Feddersen (2021) values.

This is a grid/setup generator and a starting point for the case, not a validated production CROCO configuration.
