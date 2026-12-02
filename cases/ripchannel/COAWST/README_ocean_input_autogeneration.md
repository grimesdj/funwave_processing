# Automatic generation of `ripchannel_ocean.in`

The two-stage workflow no longer requires a pre-existing, case-specific
`ripchannel_ocean.in`. The normal workflow generates it directly from the
FUNWAVE `input.txt` and the requested MATLAB options.

## Template selection

When `build_coawst_case` is called with

```matlab
'Coawst','/path/to/COAWST'
```

and no explicit `OceanTemplate`, it automatically reads

```text
/path/to/COAWST/Projects/Rip_current/ocean_rip_current.in
```

That stock COAWST `Rip_current` input is used as the ROMS template. The
source file in the COAWST checkout is never modified. A new file is written
into the case output directory as `ripchannel_ocean.in`.

An alternate same-version template can still be supplied with `OceanTemplate`.

## Case-specific values patched by MATLAB

The builder derives the horizontal dimensions from `Mglob`, `Nglob`,
`DX`, `DY`, and `DEPTH_FILE`, then updates the corresponding ROMS settings:

- `Lm`, `Mm`: interior horizontal grid dimensions.
- `N`: requested `VerticalLayers`.
- `NTIMES`, `DT`, `NDTFAST`: integration duration and time stepping.
- `NAVG`: averaging interval, selected so `NAVG * DT = 30 s`.
- `NRST`, `NHIS`: restart and history output intervals.
- `NtileI`, `NtileJ`: decomposition settings.
- `GRDNAME`: generated `ripchannel_grid.nc`.
- History, average, restart, diagnostic, and initial-condition filenames.
- `VARNAME`: points to the `varinfo.yaml` in the selected COAWST checkout
  when that file is present.

The existing `patchOcean` routine also sets the east/open and south/north
periodic ROMS boundary configuration used by this starter. Other ROMS
physics, mixing, turbulence, and vortex-force options remain inherited from
the selected `Rip_current` template unless explicitly patched by the builder.

## Main driver

`main_ripchannel_coawst.m` now only needs the COAWST repository path; it does
not look for or require an already generated `ripchannel_ocean.in`:

```matlab
result = build_coawst_case(funwaveINPUT, ...
    'NestBoundaryFile',nestFile, ...
    'Out',coupledDir, ...
    'Coawst',coawstRoot, ...
    'VerticalLayers',10, ...
    'Coarsen',1, ...
    'Hours',6, ...
    'Dt',1.0, ...
    'Ndtfast',40);
```

The `PreserveOceanInput` option remains only for backward compatibility with
an explicitly supplied, fully configured ocean input. It should not be used
for normal FUNWAVE-to-COAWST case generation.

## Validation caveats

This is input-file generation, not a guarantee that the selected input is
valid for every COAWST revision. Before production runs:

1. Confirm the selected stock `Rip_current/ocean_rip_current.in` belongs to
the same COAWST source revision used to compile the executable.
2. Check that `Lm`, `Mm`, `N`, `DT`, `NTIMES`, and `NAVG` are correctly read
by ROMS from the generated file.
3. Check that `ripchannel_grid.nc` dimensions match `Lm+2` by `Mm+2` rho
points and the desired staggered dimensions.
4. Verify the configured ROMS lateral boundary conditions and the COAWST
MCT/SCRIP interpolation weights for the actual grid pair.
5. Compile and run a short pilot; MATLAB source generation alone does not
validate ROMS boundary algorithms or the COAWST coupling setup.

The legacy `PreserveOceanInput=true` mode copies an existing input without
patching it and is therefore not suitable when the grid or run settings change.
