# FUNWAVE rip-current statistics update

These two MATLAB scripts are matched replacements for the uploaded
`compile_WaveAverageVelocity_stats.m` and `compare_WaveAverageVelocity_stats.m`.

## What changed

### 1. Raw Moulton calibration is unchanged

The comparison script fits only

- `uRip = c_uRip * Uscale0`
- `sigmaRip = c_sigmaRip * Uscale0`

using the narrow-spread subset (`spread <= zeroSpreadTolerance`) for each
geometry group. No geometric ratio is multiplied into `Uscale0`, and no
geometry-adjusted `cRip` or normalized velocity fit is calculated.

The geometric quantities are retained as diagnostics and plotted against the
raw fitted `c_uRip`.

### 2. Existing masks are preserved

The channel mask remains

```matlab
channelHalfLength = cfg.channelHalfLengthFactor*meta.lc;
channelMask = abs(y-y0) <= channelHalfLength;
```

with `cfg.channelHalfLengthFactor = 2`.

The feeder mask definitions and fallback are also retained exactly as
provided. One detail to notice: the uploaded settings have
`feederInnerFactor=sqrt(8)` and `feederOuterFactor=2.0`; because the former is
larger, the initial feeder inequalities are empty and the existing fallback
to the two grid rows immediately outside the channel mask is used. The scripts
do not reorder or change those bounds; the fallback masks are used by both the
velocity and transport calculations.

### 3. Two different width definitions are archived

**Velocity-profile FWHM widths** preserve the original diagnostic:

- `WripY_crest`, `WripY_BP`: FWHM of the positive time-mean rip-jet velocity.
- `WfeederX`: FWHM of the absolute feeder-difference profile.

**Transport-equivalent widths** use a depth-integrated, directed transport
profile `q`:

\[
W_Q = \frac{\int q(s)\,ds}{\max_s q(s)}.
\]

For the rip, `q = H max(U,0)` is time-averaged at the bar crest / breakpoint
and integrated over the existing channel mask (the same mask used for `uRip(t)`). For the two feeders, the
script uses the existing low-y and high-y masks, selecting `V>0` on the
low-y side and `V<0` on the high-y side, and sums their alongshore-band-mean
transport profiles. This gives `WripY_transport_crest`,
`WripY_transport_BP`, and `WfeederX_transport`.

The transport-equivalent width is the width of a top-hat profile having the
same integrated transport and the same peak transport density. Unlike FWHM,
it integrates the positive directed transport profile over the selected support
(the channel mask for rip transport; the existing feeder-current bands for feeder
transport), including tails within that support.

### 4. Effective depths and continuity diagnostic

The effective depths are transport-weighted:

\[
H_r = \frac{\int H\,q_r\,dy}{\int q_r\,dy},\qquad
H_f = \frac{\int H\,q_f\,dx}{\int q_f\,dx}.
\]

Here `q=H*directed_velocity`, so the numerator is evaluated using
`H^2*directed_velocity`.

The scripts archive `Qrip_crest`, `Qrip_BP`, `Qfeeder`, and
`transportClosure = Qfeeder/Qrip_crest`. This is a diagnostic closure check;
it need not equal one if the selected sections do not capture all exchange,
or if storage / other pathways matter.

The three geometry diagnostics are distinct:

- `geometryWidthRatio`: feeder/rip FWHM width ratio.
- `geometryWidthRatio_transport`: feeder/rip transport-equivalent width ratio.
- `geometryDepthWidthRatio`: `(Hf*WfeederX)/(Hr*WripY_crest)`, an approximate
  depth-times-FWHM cross-sectional-area ratio.

The transport-equivalent width ratio already uses `H*|u|`; do not multiply it
by `Hf/Hr` again. Effective depths are also retained independently.

## Outputs

The compile script saves the combined archive to `mat_data/BulkVelocityStats.mat`
and case figures under `case_figures/<CASE>/`.

The comparison script saves CSV tables and figures under `comp_figures/`.
The new plots include raw `cRip` versus the geometric diagnostics, direct
FWHM-versus-transport-width comparisons, effective depths, and feeder/rip
transport closure.

## Run order

1. Run `compile_WaveAverageVelocity_stats.m` to regenerate the MAT archive
   with the new fields.
2. Run `compare_WaveAverageVelocity_stats.m`.

The comparison script expects the newly generated archive. An older
`BulkVelocityStats.mat` will not contain the new transport-width and depth
fields.

## Validation note

The scripts were edited and statically inspected, but were not executed against
the FUNWAVE NetCDF archive in this environment. Please run one case first and
inspect its `*_rip_feeder_KE.png`, especially the transport profiles and
`Qfeeder/Qrip` closure, before processing the full ensemble.
