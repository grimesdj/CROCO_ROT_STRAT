/*======================================================================
  cppdefs_RS.h -- clean CROCO configuration for the ROT_STRAT research case

  Case: ISTE / short-crested wave-resolving inner-shelf exchange
  Grid: croco_grd_ISTE.nc, with periodic alongshore direction
  Solver: non-hydrostatic, non-Boussinesq (NBQ) + spectral directional wavemaker

  This is a standalone application header. It deliberately does NOT select
  the stock RIP or IB09 application branch. RS_CASE is the application key
  used by the companion param_RS.h edits; ROT_STRAT is a user feature key
  used in the custom initial-condition code.

  Copy this file to the filename expected by your CROCO build (normally
  OCEAN/cppdefs.h), or set the build's HEADER to cppdefs_RS.h.
======================================================================*/

/* Application selectors */
#define ROT_STRAT
#undef  RIP

/* Parallel execution: default intended allocation is 8 MPI ranks (4 x 2). */
#define MPI
#undef  OPENMP
#undef  MPI_OPT
#undef  NC4PAR              /* serial NetCDF build; do not request parallel NetCDF I/O */
#undef  PARALLEL_FILES
#define SPLITTING_X   4
#define SPLITTING_ETA 2

/* Three-dimensional, wave-resolving non-hydrostatic dynamics. */
#define SOLVE3D
#define UV_ADV
#define UV_COR
#define NBQ
#define NBQ_PRECISE
#define LIMIT_BSTRESS

/* Advection schemes recommended by the CROCO NBQ / FLASH_RIP setup. */
#define UV_HADV_WENO5
#define UV_VADV_WENO5
#define W_HADV_WENO5
#define W_VADV_WENO5
#define TS_HADV_WENO5      /* temperature and passive-dye advection */
#define TS_VADV_WENO5

/* CROCO directional-spectrum wavemaker (JONSWAP is the default spectrum). */
#define WAVE_MAKER
#define WAVE_MAKER_SPECTRUM
#define WAVE_MAKER_DSPREAD
/* For non-zero mean wave angle, also enable WAVE_MAKER_OBLIQUE. */
#undef  WAVE_MAKER_OBLIQUE

/* Grid and domain. The generated NetCDF grid is read at runtime. */
#define NEW_S_COORD
#undef  ANA_GRID
#define MASKING
#define WET_DRY
#define NS_PERIODIC

/* Offshore wave-maker boundary. */
#define OBC_WEST
#define OBC_SPECIFIED_WEST
#define ANA_BRY
#define FRC_BRY
#define Z_FRC_BRY
#define M2_FRC_BRY
#define M3_FRC_BRY
#define T_FRC_BRY
#define SPONGE

/* Initial state is supplied by the custom ana_initial routine. */
#define ANA_INITIAL

/* Temperature is an active tracer; salinity is not used in this thermal case. */
#define TEMPERATURE
#undef  SALINITY
#undef  NONLIN_EOS

/* No atmospheric, freshwater, or bottom heat forcing in the idealized case.
   Implement these analytical routines as zero fluxes in analytical.F. */
#define ANA_SMFLUX
#define ANA_STFLUX
#define ANA_SRFLUX
#define ANA_BTFLUX
#undef  BULK_FLUX
#undef  QCORRECTION

/* Turbulence closure and time-averaged diagnostics. */
#define GLS_MIXING_3D
#define GLS_KOMEGA
#define AVERAGES
#define AVERAGES_K

/* One passive dye is available for exchange-pathway diagnostics.
   Initialize it in ana_initial.F under #ifdef ROT_STRAT. */
#define PASSIVE_TRACER

/* Explicitly leave wave-averaged forcing and IB09-specific choices disabled. */
#undef  MRL_WCI
#undef  WKB_WWAVE
#undef  WAVE_OFFLINE
#undef  WAVE_ROLLER
#undef  WAVE_STREAMING
#undef  WAVE_FRICTION
#undef  OW_COUPLING
#undef  OA_COUPLING
#undef  PSOURCE
#undef  PSOURCE_NCFILE
#undef  SEDIMENT
#undef  BBL
#undef  BIOLOGY
#undef  FLOATS
#undef  STATIONS

/* The standard CROCO developer definitions and global options remain active. */
#include "cppdefs_dev.h"
#include "set_global_definitions.h"
