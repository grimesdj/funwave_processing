/*
 * COAWST application: ripchannel
 * x increases offshore, y is alongshore (periodic).
 * Based on COAWST Projects/Inlet_test/Coupled/inlet_test.h.
 * Keep the COAWST distribution's ROMS/Include/cppdefs.h UNMODIFIED.
 * Build: ROMS_APPLICATION=RIPCHANNEL; MY_HEADER_DIR=<this folder>
 */
#define ROMS_MODEL
#define SWAN_MODEL
#define MCT_LIB

#define SOLVE3D
#define MASKING
#define NS_PERIODIC
#define UV_ADV
#define UV_VIS2
#define MIX_S_UV
#define DJ_GRADPS
#define SPLINES_VDIFF
#define SPLINES_VVISC
#define OMEGA_IMPLICIT
#undef UV_COR

/* COAWST native wave-current interaction: vortex force, not the standalone
 * SWAN FORCE / -div(S) output. Do not simultaneously enable WEC_MELLOR. */
#define WEC_VF
#undef WEC_MELLOR
#define WDISS_WAVEMOD
#define SWAN_SINGLESPEC

/* First validation run uses fixed bathymetry and fixed wet mask.
 * Enable WET_DRY only after testing shoreline handling. */
#undef WET_DRY
#undef SEDIMENT
#undef SED_MORPH
#undef SALINITY

#define ANA_INITIAL
#define ANA_SMFLUX
#define ANA_STFLUX
#define ANA_SSFLUX
#define ANA_BPFLUX
#define ANA_BTFLUX
#define ANA_BSFLUX
#define ANA_SPFLUX
#define ANA_SRFLUX
#define ANA_FSOBC
#define ANA_M2OBC

#define GLS_MIXING
#define RI_SPLINES
#define KANTHA_CLAYSON
#define N2S2_HORAVG

/* Simple initial bottom drag; adjust after first hydrodynamic run. */
#undef SSW_BBL
#undef MB_BBL
#undef SG_BBL
#define UV_QDRAG

#define AVERAGES
#define DIAGNOSTICS_UV
#undef OUT_DOUBLE
