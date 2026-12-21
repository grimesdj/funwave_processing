# FUNWAVE-TVD rip-channel statistics workflow (RS revision)

This bundle contains:

1. `compile_WaveAverageVelocity_stats_RS.m` — processes each run listed in `runs_to_process.mat`, calculates run-level current, energy and spectrum diagnostics, saves a combined MAT archive, and writes per-run figures to `case_figures`.
2. `compare_WaveAverageVelocity_stats_RS.m` — fits geometry-specific Moulton-style coefficients using zero-directional-spread cases, compares the full parameter set, and writes comparison figures/tables to `comp_figures`.
3. `alongshore_spectra_estimate_RS.m` — corrected standalone one-sided spatial PSD function for periodic alongshore profiles.

## 1. Input layout

The compile script assumes the existing project layout:

```text
/scratch/grimesdj/ripchannel/
    spreadRip/
        mat_data/
            runs_to_process.mat   % contains run_dirs cell array
            *info*<run-name>.mat % FUNWAVE run metadata
    gapRip/
        mat_data/...
    gapRip1/
        mat_data/...
    highRip/
        mat_data/...
    highRip1/
        mat_data/...
```

Each run's info structure should provide the fields used in the original script, in particular `runName`, `rootMat`, `xc`, `wc`, `ac`, `lc`, `rc`, `Ly`, `x_shoreline`, `x_breakpoint`, and `hWM`. The rotational decomposition file is expected to be named:

```text
funwave_<run-name>_velocity_decomposition.nc
```

and to contain `x`, `y`, `dep`, `eta`, `Urot_mean`, `Vrot_mean`, `Urot`, and `Vrot`. The assumed field arrangement is `[y,x]` for mean fields and `[y,x,time]` for time-dependent fields. The script attempts to transpose `[x,y]` input, then checks dimensions and stops with a descriptive error if they do not match.

Edit the `USER SETTINGS` section at the top of the compile script to change `rootDIR`, `CASES`, feeder-band widths, spectral smoothing, output interval fallback, or graphics behavior.

## 2. Definitions used

### Rip-current maximum and pulsing

For each saved time, at the bar-crest and breakpoint cross-shore stations, the script calculates

\[
u_{\rm Rip}(t;x_s)=\max_{y\in\mathcal C}\{U_{\rm rot,mean}(y,x_s)+U_{\rm rot}(y,x_s,t)\},
\]

where the channel mask follows the previous script's definition,

\[
\mathcal C: |y-L_y/2| < l_c.
\]

The archived `uRip` is the temporal mean of the bar-crest maximum series, and `sigmaRip` (also archived as `stdRip`) is its sample standard deviation. `uRip_BP` and `sigmaRip_BP` are the corresponding breakpoint values. Time series at both stations are retained in the run record.

These statistics describe variability at the cadence of the saved rotational fields. When those inputs are 30-second wave-averaged snapshots, `sigmaRip` describes pulsing of the wave-averaged rip maximum, not the within-wave-cycle velocity variance.

### Rip jet and feeder profiles

`uRip_vs_y_crest` and `uRip_vs_y_BP` are time averages of total rotational cross-shore velocity (`Urot_mean + Urot`) at the corresponding x stations.

The feeder profile is computed as requested:

\[
v_{\rm Feeder}(x,t)=\langle V_{\rm mean}+V\rangle_{y_0-2l_c<y<y_0-l_c}
-\langle V_{\rm mean}+V\rangle_{y_0+l_c<y<y_0+2l_c},
\]

with `y0=Ly/2`. Thus `vFeeder_vs_x` is the time mean of the low-y minus high-y feeder-band difference. The default bands are immediately outside the same `|y-y0|<lc` channel mask used in the earlier analysis. Change `feederInnerFactor` and `feederOuterFactor` at the top of the compile script if you want different bands.

The script estimates current widths using a full width at half maximum (FWHM): positive rip-jet profile around the y-domain centre, and absolute feeder-difference profile in x. These are diagnostics and are `NaN` if a profile does not have resolvable half-maximum crossings inside the domain.

The geometry ratio is

\[
R_W = W_{\rm feeder,x}/W_{\rm rip,y}.
\]

The comparison script uses an editable exploratory multiplier

\[
G=R_W^{\alpha},\qquad \alpha=0.5\;\text{by default}.
\]

The width ratio itself is always retained. The square-root correction is a hypothesis to test, not a theoretically established law; change `geometryExponent` in the comparison script to test another exponent or set it to zero to disable the correction.

### Domain-integrated kinetic energy

The run-level depth-weighted mean and eddy kinetic energy are calculated per unit density:

\[
MKE=\frac12\int_A \overline H\,(U_{\rm mean}^2+V_{\rm mean}^2)\,dA,
\]

\[
EKE=\frac12\int_A \overline{H(U'^2+V'^2)}\,dA.
\]

The horizontal integration uses cell areas inferred from the x and y coordinate vectors. The integrated units per unit density are m^5 s^-2. Area-normalized versions are also archived.

### Alongshore and cross-shore spectra

At three x locations—middle of the trough/terrace region, bar crest, and breakpoint—the script computes alongshore one-sided PSDs separately for `U` and `V`, and separately for mean fields (`Urot_mean`, `Vrot_mean`) and eddy fields (`Urot`, `Vrot`). Eddy PSDs are averaged over saved times.

Cross-shore PSDs are calculated on the rip centreline and on south/north feeder rows. For nonperiodic x, a symmetric Hamming window is applied. Alongshore y is treated as periodic and is not tapered. If y includes a duplicated periodic endpoint, the duplicate is removed before the FFT.

Wavenumbers are in cycles m^-1 (the convention used by the original `alongshore_spectra_estimate.m`), and spectra have units velocity^2 m. The spatial PSD normalization is corrected to

\[
S(k)=\frac{\Delta s}{\sum_n w_n^2}|\mathcal F\{wq\}|^2,
\]

with one-sided doubling of positive frequencies excluding DC and Nyquist. The zero-wavenumber mode is stored but omitted from log-log plots. The alongshore transform is unwindowed because the domain is periodic. The old helper's normalization (`|FFT|^2/(dy*N)`) was not dimensionally consistent for a PSD in cycles/m; the new helper uses `dy/N` for an unwindowed periodic record, satisfying Parseval's relation.

The compile script also stores temporal PSDs of the crest and breakpoint rip-maximum time series. It reads a time coordinate named `time`, `Time`, `t`, `time_avg`, or `time_average` when available. If none is available, it uses `cfg.defaultStatsDt` (default 30 s; chosen to align with the previous comparison script's `compute_spectra(...,30,...)` call). **Verify this fallback against the actual sampling interval before interpreting pulsing frequencies.**

## 3. Run the scripts

1. Edit the settings at the top of `compile_WaveAverageVelocity_stats_RS.m`, particularly `rootDIR` and `CASES`.
2. Run the compile script. It writes:
   - `rootDIR/mat_data/BulkVelocityStats_RS.mat` (combined archive; does not overwrite the legacy `BulkVelocityStats.mat`)
   - one `WaveAverageVelocityStats_RS.mat` in each processed case's `mat_data`
   - per-run figures under `rootDIR/case_figures/<CASE>/`
3. Run `compare_WaveAverageVelocity_stats_RS.m`. It reads the `_RS` combined archive and writes coefficient/run-summary CSV files and comparison figures under `rootDIR/comp_figures/`.

## 4. Important interpretation and validation checks

- `uRip` is the mean of instantaneous-in-time maxima along y, not the maximum of the time-mean field. `sigmaRip` is the temporal standard deviation of that maximum series.
- The channel mask intentionally follows the legacy analysis (`|y-Ly/2|<lc`). Confirm that `info.lc` denotes the half-width of that y-mask in every geometry. If `lc` has a different geometric interpretation in any case, edit `channelHalfLengthFactor` or replace this mask with the correct case metadata.
- The feeder regions are set by the two adjacent bands `lc` to `2*lc` from the centreline. Confirm these bands are outside the physical channel and do not overlap the periodic boundary.
- Check that x and y coordinates are in metres, and that the velocity fields are depth-averaged fields with consistent sign conventions across runs.
- The spectral analyses assume y is a uniform periodic grid. The helper can detect a duplicated endpoint; the compile script's internal function resamples nonuniform coordinates before transforming. For periodic y, confirm `info.Ly` matches the true periodic length.
- The cross-shore transform resamples a nonuniform x grid to a uniform coordinate before applying the Hamming window. This makes the FFT wavenumber axis meaningful but introduces interpolation; inspect sensitivity to resolution and x-range.
- The zero-spread coefficient fit is performed independently for each geometry key, using all finite zero-spread runs in that geometry. The fit is through the origin, matching the original Moulton-style coefficient approach.
- The `geometryExponent=0.5` multiplier is exploratory. Review the raw `WfeederX_m`, `WripY_m`, and `WidthRatio` values before treating the corrected scale as physically meaningful.
- The scripts were written against the uploaded MATLAB files and their stated variable conventions, but could not be executed against your FUNWAVE NetCDF run archive in this environment. Please test on one representative run first and inspect the generated profiles, sampling interval, masks, and Parseval/variance consistency before processing the full ensemble.
