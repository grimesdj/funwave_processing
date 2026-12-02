clear; close all; clc

% Add the folder containing build_ripchannel_swan_outer.m and
% build_coawst_case.m. Also retain the existing FUNWAVE helper path.
thisDir = fileparts(mfilename('fullpath'));
addpath(thisDir);
addpath('/Users/derekgrimes/git/funwave/cases/ripchannel/code_belegaer/');

% ---------------------------------------------------------------
% Select one FUNWAVE rip-channel case
% ---------------------------------------------------------------
archDIR  = '/Users/derekgrimes/OneDriveUNCW/SED/ripchannel/coawst/';
coawstRoot = '/Users/derekgrimes/git/coawst';
projectDir = fullfile(coawstRoot,'Projects','ripchannel');

runBATHY = 'spreadRip'; %#ok<NASGU> % retained for your run-family organization
gridNAME = 'barRip1';
runWAVES = 'h10t10s10d00';
funwaveINPUT = fullfile(archDIR,[gridNAME,'_',runWAVES,'_input.txt']);

% The ROMS input is generated automatically from the COAWST Rip_current
% template by build_coawst_case.m. No case-specific ripchannel_ocean.in
% needs to exist beforehand.

% Separate work directories for the outer SWAN-only run and inner COAWST run.
outerDir = fullfile(projectDir,['SWAN_outer_',gridNAME,'_',runWAVES]);
% Generate the inner COAWST files in the case directory. The builder writes
% ripchannel_ocean.in there from the stock template on every case generation.
coupledDir = projectDir;

% ---------------------------------------------------------------
% Stage 1: coarse SWAN-only run on enlarged alongshore domain
% ---------------------------------------------------------------
% Final outer length = 4*Ly. The original FUNWAVE domain is centered,
% so 1.5*Ly is added at the south and 1.5*Ly at the north. The outer
% alongshore grid spacing is 4*DY; x and DX are unchanged.
outer = build_ripchannel_swan_outer(funwaveINPUT, ...
    'Out',outerDir, ...
    'AlongshoreFactor',4, ...
    'AlongshoreCoarsen',4, ...
    'Verbose',true);

% SWAN 41.51 launcher. Set RunOuterSWAN=false if you prefer to execute
% the generated input manually in Terminal.
swanrun = '/Users/derekgrimes/SWAN-41.51-macOS/bin/swanrun';
RunOuterSWAN = false;

if RunOuterSWAN
    if ~isfile(swanrun)
        error('Cannot find SWAN launcher: %s',swanrun);
    end
    cmd = sprintf('cd "%s" && "%s" -input swan_outer_ripchannel',outerDir,swanrun);
    fprintf('\nRunning outer SWAN:\n%s\n',cmd);
    [status,cmdout] = system(cmd);
    if status ~= 0
        error('Outer SWAN failed (status %d):\n%s',status,cmdout);
    end
end

nestFile = outer.nestFile;
if ~isfile(nestFile)
    fprintf(['!!WARNING!! Outer SWAN has not produced %s.\nCheck %s before running the coupled case.\n'], ...
        nestFile,outerDir);
end

% ---------------------------------------------------------------
% Stage 2: COAWST on the original, smaller FUNWAVE domain
% ---------------------------------------------------------------
% BOUNDNEST1 reads the 2-D spectral boundary data produced by NESTOUT.
% No case-specific ROMS ocean input is required: the builder starts from
% COAWST/Projects/Rip_current/ocean_rip_current.in and patches it using
% this FUNWAVE input.txt and the options below.
result = build_coawst_case(funwaveINPUT, ...
    'NestBoundaryFile',nestFile, ...
    'Out',coupledDir, ...
    'Coawst',coawstRoot, ...
    'VerticalLayers',10, ... % patches ROMS N in generated ripchannel_ocean.in
    'Coarsen',1, ...         % keep the original FUNWAVE x-y grid
    'Hours',6, ...           % patches ROMS NTIMES and inner SWAN duration
    'Dt',1.0, ...
    'Ndtfast',40);

fprintf('\nCompleted input generation.\n');
fprintf('Outer SWAN directory: %s\n',outerDir);
fprintf('NESTOUT boundary file: %s\n',nestFile);
fprintf('Inner coupled COAWST directory: %s\n',result.out);
fprintf('ROMS input generated from Rip_current template: %s\n', ...
    fullfile(result.out,'ripchannel_ocean.in'));
