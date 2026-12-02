# SWAN-to-Bowen MATLAB coupling

This package runs an external SWAN installation on a FUNWAVE-TVD rip-channel bathymetry, reads SWAN's gridded wave outputs, and supplies the resulting wave forcing to the nonlinear Bowen solver.

## Files

- `run_ripchannel_swan.m` writes a SWAN bottom grid and command file, launches `swanrun`, reads SWAN block output, and returns a `wave` structure.
- `ripchannel_bowen_nonlinear.m` is the revised nonlinear solver. It accepts `opts.waveData` or `opts.waveDataFile` in addition to the earlier reduced wave-theory branch.
- `ripchannel_swan_example.m` shows the end-to-end workflow using `prep_local_ripchannel_info`.

## What SWAN outputs and what is used

The SWAN command file requests `HSIGN`, `DIR`, `DEPTH`, `DISSURF`, `QB`, and `FORCE` on `COMPGRID`.

- `FORCE` is the wave-induced force per horizontal area, equal to `-div(S)` for the radiation-stress tensor. It is exported as two vector components and is used directly in the nonlinear Bowen momentum equations as `FORCE/rho`.
- `DISSURF` is depth-induced breaking dissipation only. The generated SWAN input explicitly sets `inrhog=1`, so it is output in W/m^2 (true energy units).
- `QB` is the Battjes-Janssen fraction of breaking waves.
- `HSIGN` and `DIR` are SWAN's integrated significant wave height and mean propagation direction.

**Sxx, Sxy, and Syy are not separate standard SWAN BLOCK output fields.** The nonlinear solver does not need those tensors when `FORCE` is supplied: differentiating them again would be redundant. If the tensors themselves are required for a separate analysis, export `SPEC2D` spectra and integrate the spectrum using SWAN's radiation-stress definitions, or extend SWAN output/source code to write the tensor components.

The routine also calculates a Bonneton-equivalent dissipation acceleration

\[
D_B = \frac{|D_{\rm surf}|}{\rho h c_\phi},\qquad
(D_B e_k)_x=D_B\cos(\mathrm{DIR}),\quad
(D_B e_k)_y=D_B\sin(\mathrm{DIR}).
\]

This is an **integrated-direction approximation**: it uses SWAN's mean direction. A fully direction-resolved dissipative-force vector would require post-processing the directional spectrum and its breaking sink, rather than just the integrated `DISSURF` and `DIR` fields. Do not add this Bonneton force to the Bowen `FORCE` term in the same momentum equation; these are alternative descriptions of wave forcing, not additive forcings.

## Requirements

1. MATLAB with `system`, `load`, and standard array functions.
2. A compiled SWAN installation and its `swanrun` launcher on the machine where MATLAB is running.
3. Your existing `prep_local_ripchannel_info` function and FUNWAVE run metadata.
4. The patched `ripchannel_bowen_nonlinear.m` in the MATLAB path.

Set `swanOpts.swanrun` in `ripchannel_swan_example.m` to the absolute path to the SWAN `swanrun` script. For an HPC run, set `swanOpts.parallel` to e.g. `'-omp 4'` or `'-mpi 8'`, as supported by your SWAN build.

## Grid, direction, and boundary conventions

- The input bathymetry follows `make_ripchannel_bathy.m`: `info.h(y,x)` is positive water depth, and x increases offshore.
- Land and nonpositive-depth cells are written as SWAN bottom-grid exception values.
- Incident waves enter the EAST boundary and propagate shoreward.
- The run uses SWAN Cartesian directions (direction TO which waves propagate). With the user's convention `e_k=[-cos(Dp), sin(Dp)]`, the boundary direction passed to SWAN is `180 - info.Dp` degrees.
- SWAN's `DSPR DEGREES` is the standard deviation of its cosine-power directional distribution. It is not exactly the same distribution as a Gaussian directional spread; it is used here as a practical match to the user's spread parameter.
- Alongshore side boundaries are not explicitly periodic in this setup. The current run uses the full long alongshore domain; check edge effects and consider adding a buffer/periodic treatment if edge refraction matters.
- The bathymetry is coarsened by an integer stride when `numel(info.h)>swanOpts.maxCells`. Increase `maxCells` to retain more detail. Verify that the bar/channel widths remain resolved.

## Run

Edit and execute `ripchannel_swan_example.m`. The driver writes the following files in `swanOpts.workDir`:

- `ripchannel.bot`: SWAN bathymetry input
- `ripchannel_swan.swn`: generated SWAN command file
- `ripchannel_swan.prt` and/or `swan_stdout.log`: SWAN logs (the exact print filename is launcher/version dependent)
- `swan_fields.mat`: SWAN block outputs
- `waveData_from_SWAN.mat`: normalized MATLAB coupling structure
- `bowen_from_swan.mat`: nonlinear circulation solution

## Important validation steps

- Inspect the generated `.swn` file and SWAN print log after the first run.
- Confirm that the `FORCE` field has two correctly oriented components. SWAN versions differ in how the MATLAB block writer names/stores vector components; `orientForce` handles common layouts and fails with an informative error if its layout is not recognized.
- Plot `HSIGN`, `QB`, and `DISSURF` before running the nonlinear solver. Confirm that breaking occurs over the shoals and is not artificially clipped per directional bin.
- Check the sign of `FORCE` with a simple normally incident plane-beach test.
- Compare `DISSURF` with `DISSIP`: `DISSURF` isolates depth-induced breaking, whereas `DISSIP` includes the other active dissipation mechanisms as well.
- Run sensitivity tests for SWAN directional/frequency resolution and for the working-grid coarsening stride.

The package generates the SWAN command file and MATLAB coupling but has not been executed against a local SWAN binary in the creation environment. The first local run is therefore a configuration/reader validation step. The MATLAB BLOCK reader may need a small adjustment in `orientForce` for the exact SWAN build in use.

## References

- SWAN User Manual, commands `CGRID`, `INPGRID`, `READINP`, `BOUNDSPEC`, `BREAKING`, and `BLOCK`.
- SWAN Technical Documentation, Battjes-Janssen depth-induced breaking source term.
- Bowen, A. J. (1969). *Rip currents. 1. Theoretical investigations*. Journal of Geophysical Research, 74, 5467-5478.
- Bonneton, P., Bruneau, N., Castelle, B., & Marche, F. (2010). *Large-scale vorticity generation due to dissipating waves in the surf zone*. Discrete and Continuous Dynamical Systems - Series B, 13, 729-738.
