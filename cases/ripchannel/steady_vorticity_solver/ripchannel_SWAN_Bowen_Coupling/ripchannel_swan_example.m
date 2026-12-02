% Example: run SWAN and use its wave forcing in the nonlinear Bowen solver.
% Edit the paths and runID to match your local ripchannel directory.

clear; close all; clc

archiveDIR = '/Users/derekgrimes/OneDriveUNCW/SED/ripchannel/steady_vorticity_solution/'
addpath('/Users/derekgrimes/git/funwave/cases/ripchannel/code_belegaer/')

runBATHY = 'spreadRip';
gridName = 'barRip1';
runWAVES = 'h10t10s10d10';  % example: Hs=1 m, Tp=10 s, spread=10 deg

% Load the bathymetry and wave/run metadata created by your existing tools.
info = ripchannel_run_info(runBATHY,[gridName,'_',runWAVES],1,gridName);
info.archiveDIR = archiveDIR;

% contain the generated bathymetry arrays.
if ~isfield(info,'h') || ~isfield(info,'x') || ~isfield(info,'y')
    info = make_ripchannel_bathy(info,0);
end

% SWAN executable launcher. On Linux/HPC this is commonly the path to the
% SWAN distribution's `swanrun` script. For an MPI job, use '-mpi 8'.
swanOpts = struct();
swanOpts.swanrun = '/Users/derekgrimes/SWAN-41.51-macOS/bin/swanrun';
swanOpts.parallel = '-omp 6';             % e.g. '-omp 4' or '-mpi 8'
swanOpts.workDir = fullfile(info.archiveDIR,'swan_theory');
swanOpts.maxCells = numel(info.h)/100;         % SWAN wave grid resolution
swanOpts.ndir = 72;
swanOpts.nfreq = 30;
swanOpts.gammaBJ = 0.5;             % SWAN Battjes-Janssen default
swanOpts.alphaBJ = 1.0;
swanOpts.verbose = true;

% Run SWAN, then load Hs, DIR, DEPTH, DISSURF, QB and FORCE.
wave = run_ripchannel_swan(info,swanOpts);

% Use SWAN FORCE = -div(S) directly in Bowen's nonlinear momentum balance.
bowenOpts = struct();
bowenOpts.waveData = wave;
bowenOpts.saveFile = fullfile(info.archiveDIR,'swan_theory');
bowenOpts.friction = 'bottom';
bowenOpts.bottomDrag = 0.02;
bowenOpts.cfl = 0.10;
bowenOpts.relax = 0.25;
bowenOpts.forcingRampIterations = 500;
bowenOpts.maxIter = 6000;
bowenOpts.checkEvery = 100;
bowenOpts.doPlot = true;
bowenOpts.verbose = true;

out = ripchannel_bowen_nonlinear(info,bowenOpts);
save(fullfile(swanOpts.workDir,'bowen_from_swan.mat'),'out','wave','-v7.3');

% Optional Bonneton vorticity-source diagnostic from SWAN breaking loss.
% BonnetonD is DISSURF/(rho*h*c_phi), and the direction is SWAN Cartesian DIR.
[dBy_dx,~] = gradient(wave.BonnetonFy,median(diff(wave.x)),median(diff(wave.y)));
[~,dBx_dy] = gradient(wave.BonnetonFx,median(diff(wave.x)),median(diff(wave.y)));
sourceBonneton = dBy_dx - dBx_dy;
figure('Color','w');
imagesc(wave.x,wave.y,sourceBonneton); axis xy tight; colorbar
xlabel('Cross-shore x [m]'); ylabel('Alongshore y [m]');
title('Bonneton-equivalent vorticity source from SWAN DISSURF');
