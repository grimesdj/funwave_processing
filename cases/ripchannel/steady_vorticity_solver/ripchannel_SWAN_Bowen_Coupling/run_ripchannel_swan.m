function wave = run_ripchannel_swan(info,opts)
%RUN_RIPCHANNEL_SWAN Run SWAN on a FUNWAVE rip-channel bathymetry.
%
% wave = run_ripchannel_swan(info,opts)
%
% Required info fields: x, y, h, Hs, Tp. Optional: Dp, spread.
%
% SWAN must be installed separately. By default this calls the SWAN
% distribution's UNIX launcher, `swanrun -input <case>`. Set opts.swanrun
% to the full path to swanrun (or swanrun.bat on Windows), or set
% opts.runCommand to a custom command template containing {case}.
%
% Main SWAN outputs:
%   HSIGN, DIR, DEPTH, DISSURF, QB, FORCE
%
% Important: standard SWAN BLOCK output does not expose Sxx, Sxy and Syy
% individually. FORCE is SWAN's -div(S) vector (N/m^2), which is directly
% what the depth-integrated Bowen momentum equation needs. DISSURF is the
% depth-induced breaking dissipation (W/m^2). The routine stores the SWAN
% radiation-stress force and a Bonneton-equivalent D vector estimate.
%
% The grid is coarsened before SWAN is run if numel(info.h)>opts.maxCells.
% x increases offshore, so incident waves enter at the EAST boundary and
% propagate toward negative x. SWAN is explicitly set to CARTESIAN
% directions: dir = 180 - info.Dp.

if nargin < 2 || isempty(opts), opts = struct(); end
opts = setdef(opts,'workDir',fullfile('~/','swan_ripchannel_run'));
opts = setdef(opts,'swanrun','swanrun');
opts = setdef(opts,'runCommand','');
opts = setdef(opts,'parallel','');       % e.g. '-omp 4' or '-mpi 8'
opts = setdef(opts,'maxCells',200000);
opts = setdef(opts,'ndir',72);
opts = setdef(opts,'nfreq',30);
opts = setdef(opts,'fminFactor',0.5);
opts = setdef(opts,'fmaxFactor',2.5);
opts = setdef(opts,'cdcap',99999.0);
opts = setdef(opts,'uscap',1.0);       % retained from the previous SET line
opts = setdef(opts,'inrhog',1);        % 1 = true-energy output
opts = setdef(opts,'hsrerr',0.10);
opts = setdef(opts,'gammaBJ',0.73);
opts = setdef(opts,'alphaBJ',1.0);
opts = setdef(opts,'jonswapGamma',3.3);
opts = setdef(opts,'swanDspr',[]);
opts = setdef(opts,'keepFiles',true);
opts = setdef(opts,'verbose',true);
opts = setdef(opts,'run',true);
opts = setdef(opts,'rho',1025.0);
opts = setdef(opts,'gravity',9.81);

required = {'x','y','h','Hs','Tp'};
for k=1:numel(required)
    if ~isfield(info,required{k})
        error('run_ripchannel_swan:MissingInfo','info.%s is required.',required{k});
    end
end
x0 = info.x(:)'; y0 = info.y(:); h0 = double(info.h);
if ~isequal(size(h0),[numel(y0),numel(x0)])
    error('info.h must be [numel(info.y),numel(info.x)].');
end
if any(diff(x0)<=0) || any(diff(y0)<=0)
    error('info.x and info.y must be strictly increasing.');
end
if info.Hs<=0 || info.Tp<=0
    error('info.Hs and info.Tp must be positive.');
end

% Coarsen onto a genuinely uniform grid. Simply taking every Nth point
% and appending the final point can create a shorter last cell, which SWAN
% REGULAR grids and the coupled Bowen solver do not accept.
stride = max(1,ceil(sqrt(numel(h0)/max(100,opts.maxCells))));
nx = max(4,ceil((numel(x0)-1)/stride)+1);
ny = max(4,ceil((numel(y0)-1)/stride)+1);
x = linspace(x0(1),x0(end),nx);
y = linspace(y0(1),y0(end),ny)';
[Xq,Yq] = meshgrid(x,y);
h = interp2(x0,y0,h0,Xq,Yq,'linear');
if any(~isfinite(h(:)))
    error('Bathymetry interpolation produced non-finite values. Check info.h.');
end
if numel(x)<4 || numel(y)<4
    error('SWAN grid is too small after coarsening. Increase opts.maxCells.');
end
dx=median(diff(x)); dy=median(diff(y));

if isempty(opts.swanDspr)
    if isfield(info,'spread') && ~isempty(info.spread), dspr=info.spread; else, dspr=0; end
else
    dspr=opts.swanDspr;
end
if isfield(info,'Dp') && ~isempty(info.Dp), dp=info.Dp; else, dp=0; end
% In this model x is positive offshore; waves propagate shoreward. Under
% SWAN Cartesian convention, DIR is the direction TO which waves travel.
dirSWAN = mod(180-dp,360);

if ~exist(opts.workDir,'dir'), mkdir(opts.workDir); end
workDir = char(opts.workDir);
caseName = 'ripchannel_swan';
botFile = fullfile(workDir,'ripchannel.bot');
swnFile = fullfile(workDir,[caseName,'.swn']);
printFile = fullfile(workDir,[caseName,'.prt']);
matFile = fullfile(workDir,'swan_fields.mat');
logFile = fullfile(workDir,'swan_stdout.log');

% SWAN BOTTOM values are positive downward. Dry/land points are assigned
% an exception value so they are excluded from propagation.
bot = h;
bot(~isfinite(bot) | bot<=0) = -9999;
fid=fopen(botFile,'w');
if fid<0, error('Cannot create %s.',botFile); end
for j=1:size(bot,1)
    fprintf(fid,'%.8g ',bot(j,:)); fprintf(fid,'\n');
end
fclose(fid);

nx=numel(x); ny=numel(y); mxc=nx-1; myc=ny-1;
xlenc=x(end)-x(1); ylenc=y(end)-y(1);
fp=1/info.Tp;
flow=max(0.01,opts.fminFactor*fp);
fhigh=max(flow*1.5,opts.fmaxFactor*fp);

fid=fopen(swnFile,'w');
if fid<0, error('Cannot create %s.',swnFile); end
fprintf(fid,'PROJECT ''ripchannel'' ''SWAN''\n');
% SWAN 41.51 SET order includes cdcap, uscap, inrhog, then hsrerr.
% inrhog=1 for true-energy output (DISSURF in W/m^2).
fprintf(fid,'SET 0.0 90.0 0.05 200 1 9.81 %.8g %.8g %.8g %d %.8g CARTESIAN\n', ...
    opts.rho,opts.cdcap,opts.uscap,opts.inrhog,opts.hsrerr);
fprintf(fid,'MODE STATIONARY\n');
fprintf(fid,'COORDINATES CARTESIAN\n');
fprintf(fid,'CGRID REGULAR %.10g %.10g 0 %.10g %.10g %d %d CIRCLE %d %.8g %.8g %d\n', ...
    x(1),y(1),xlenc,ylenc,mxc,myc,opts.ndir,flow,fhigh,opts.nfreq);
fprintf(fid,'INPGRID BOTTOM REGULAR %.10g %.10g 0 %d %d %.10g %.10g EXCEPTION -9999\n', ...
    x(1),y(1),mxc,myc,dx,dy);
fprintf(fid,'READINP BOTTOM 1.0 ''ripchannel.bot'' 1 FREE\n');
fprintf(fid,'BOUND SHAPESPEC JONSWAP %.6g PEAK DSPR DEGREES\n',opts.jonswapGamma);
fprintf(fid,'BOUNDSPEC SIDE EAST CONSTANT PAR %.8g %.8g %.8g %.8g\n', ...
    info.Hs,info.Tp,dirSWAN,dspr);
fprintf(fid,'BREAKING CONSTANT %.8g %.8g\n',opts.alphaBJ,opts.gammaBJ);
% Suppress unrelated source terms; retain SWAN depth-induced breaking.
fprintf(fid,'GEN3 KOMEN\n');
fprintf(fid,'OFF QUADRUPL\n');
fprintf(fid,'OFF WCAPPING\n');
fprintf(fid,'OFF WINDGROWTH\n');
% Write SWAN-computed quantities on the computational grid. FORCE is the
% vector -div(S); DISSURF isolates depth-induced breaking dissipation.
fprintf(fid,'BLOCK ''COMPGRID'' NOHEADER ''swan_fields.mat'' LAY 3 HSIGN DIR DEPTH DISSURF QB FORCE\n');
fprintf(fid,'COMPUTE\nSTOP\n');
fclose(fid);

if opts.verbose
    fprintf('SWAN case: %s\n',swnFile);
    fprintf('Grid: %d x %d, dx=%.4g m, dy=%.4g m, stride=%d\n',nx,ny,dx,dy,stride);
    fprintf('Incident Hs=%.3g m, Tp=%.3g s, SWAN Cartesian DIR=%.3g deg, DSPR=%.3g deg\n', ...
        info.Hs,info.Tp,dirSWAN,dspr);
end

if opts.run
    if ~isempty(opts.runCommand)
        cmd = strrep(opts.runCommand,'{case}',caseName);
        cmd = strrep(cmd,'{workdir}',workDir);
    else
        if ispc
            launcher = char(opts.swanrun);
            cmd = sprintf('cmd /c "cd /d "%s" && "%s" -input %s %s > "%s" 2>&1"', ...
                workDir,launcher,caseName,char(opts.parallel),logFile);
        else
            launcher = char(opts.swanrun);
            cmd = sprintf('cd "%s" && "%s" -input %s %s > "%s" 2>&1', ...
                          workDir,launcher,caseName,char(opts.parallel),logFile);
            disp('executing: ')
            disp(cmd)
            disp(' ')
        end
    end
    [status,cmdout]=system(cmd);
    if status~=0
        error('SWAN failed (status %d). Command: %s\n%s\nSee %s and %s.', ...
            status,cmd,cmdout,logFile,printFile);
    end
else
    error('opts.run=false: command file was written but no SWAN outputs were read. Set opts.run=true after launching SWAN.');
end
if ~exist(matFile,'file')
    % Some SWAN builds place output in current directory or use the path
    % exactly as given; check case directory explicitly before failing.
    error('Expected SWAN block file was not created: %s. Inspect %s.',matFile,logFile);
end

raw=load(matFile);
% SWAN's MATLAB BLOCK output uses the parameter names as fields/variables.
Hs = getBlockField(raw,{'Hsig','HSIGN','Hs'});
Dir = getBlockField(raw,{'Dir','DIR'});
Depth = getBlockField(raw,{'Depth','DEPTH'});
Dissurf = getBlockField(raw, {'Dissurf','DISSURF','Ssurf','SSURF'});% Dissurf = getBlockField(raw,{'Dissurf','DISSURF'});
Qb = getBlockField(raw,{'Qb','QB'});
try
    Force = getBlockField(raw,{'Force','FORCE'});
catch
    Force = []; % some SWAN builds save ForceX and ForceY separately
end

Hs = orientField(Hs,ny,nx,'HSIGN');
Dir = orientField(Dir,ny,nx,'DIR');
Depth = orientField(Depth,ny,nx,'DEPTH');
Dissurf = orientField(Dissurf,ny,nx,'DISSURF');
Qb = orientField(Qb,ny,nx,'QB');
[forceX,forceY] = orientForce(Force,raw,ny,nx);

% Convert SWAN output to a waveData structure accepted by the revised
% nonlinear Bowen solver. FORCE is N/m^2 (=-div(S)); the solver divides by
% rho when assembling depth-integrated momentum tendencies.
wave = struct();
wave.x=x; wave.y=y; wave.h=Depth;
wave.Hsig=Hs; wave.Dir=Dir; wave.Dissurf=Dissurf; wave.Qb=Qb;
wave.forceX=forceX; wave.forceY=forceY;
wave.source='SWAN'; wave.swanMatFile=matFile;
wave.swanInputFile=swnFile; wave.swanPrintFile=printFile;
wave.infoHs=info.Hs; wave.infoTp=info.Tp; wave.infoDp=dp;
wave.infoSpread=dspr; wave.gridStride=stride;
wave.gammaBJ=opts.gammaBJ; wave.alphaBJ=opts.alphaBJ;
wave.rho=opts.rho; wave.gravity=opts.gravity;

% Bonneton-equivalent acceleration D e_k. SWAN DISSURF is the energy loss
% per horizontal area (W/m^2). Dividing by rho*h*c_phi converts momentum
% loss to a depth-averaged acceleration. DIR is SWAN Cartesian direction
% TO which the wave propagates. This is an integrated-direction estimate;
% a fully spectral vector sink requires SPECOUT/SPEC2D post-processing.
cp = phaseSpeed(info.Tp,Depth,opts.gravity);
Dbon = abs(Dissurf) ./ (opts.rho .* max(Depth,0.05) .* max(cp,0.05));
wave.BonnetonD = Dbon;
wave.BonnetonFx = Dbon .* cosd(Dir);
wave.BonnetonFy = Dbon .* sind(Dir);

save(fullfile(workDir,'waveData_from_SWAN.mat'),'wave','-v7.3');
if opts.verbose
    fprintf('SWAN outputs read. max(Hs)=%.3f m, max(Qb)=%.3f, max(DISSURF)=%.4g W/m^2\n', ...
        max(Hs(isfinite(Hs))),max(Qb(isfinite(Qb))),max(Dissurf(isfinite(Dissurf))));
    fprintf('Saved coupling structure: %s\n',fullfile(workDir,'waveData_from_SWAN.mat'));
end
if ~opts.keepFiles
    % Keep the coupling MAT file; remove only the large input/output text files.
    delete(botFile); delete(swnFile);
end
end

function a=getBlockField(s,names)
f=fieldnames(s); a=[];
for k=1:numel(names)
    ii=find(strcmpi(f,names{k}),1);
    if ~isempty(ii), a=s.(f{ii}); return; end
end
% Some SWAN builds wrap block fields in a single structure variable.
for k=1:numel(f)
    v=s.(f{k});
    if isstruct(v)
        ff=fieldnames(v);
        for j=1:numel(names)
            ii=find(strcmpi(ff,names{j}),1);
            if ~isempty(ii), a=v.(ff{ii}); return; end
        end
    end
end
error('Could not find SWAN BLOCK field %s. Variables found: %s', ...
    names{1},strjoin(f,', '));
end

function a=orientField(a,ny,nx,name)
a=squeeze(double(a));
if isequal(size(a),[ny nx]), return; end
if isequal(size(a),[nx ny]), a=a'; return; end
error('SWAN %s field has size %s; expected [%d %d] or [%d %d].', ...
    name,mat2str(size(a)),ny,nx,nx,ny);
end

function [fx,fy]=orientForce(F,raw,ny,nx)
% Force may be exported as a pair of named arrays or an array with a
% trailing component dimension. Prefer explicit component variables.
f=fieldnames(raw); fx=[]; fy=[];
for k=1:numel(f)
if any(strcmpi(f{k},{'ForceX','FORCEX','Force_x','FrcX','Fx','WForce_x'})); fx = raw.(f{k}); end
if any(strcmpi(f{k},{'ForceY','FORCEY','Force_y','FrcY','Fy','WForce_y'})), fy = raw.(f{k}); end
end
%
if isempty(fx) || isempty(fy)
    if isstruct(F)
        ff=fieldnames(F);
        for k=1:numel(ff)
            if any(strcmpi(ff{k},{'x','fx','forcex'})), fx=F.(ff{k}); end
            if any(strcmpi(ff{k},{'y','fy','forcey'})), fy=F.(ff{k}); end
        end
    elseif isnumeric(F) && ndims(F)==3
        sz=size(F);
        if sz(1)==ny && sz(2)==nx && sz(3)>=2
            fx=F(:,:,1); fy=F(:,:,2);
        elseif sz(1)==nx && sz(2)==ny && sz(3)>=2
            fx=F(:,:,1)'; fy=F(:,:,2)';
        elseif sz(1)>=2 && sz(2)==ny && sz(3)==nx
            fx=squeeze(F(1,:,:)); fy=squeeze(F(2,:,:));
        elseif sz(1)>=2 && sz(2)==nx && sz(3)==ny
            fx=squeeze(F(1,:,:))'; fy=squeeze(F(2,:,:))';
        end
    elseif isnumeric(F) && isequal(size(F),[ny,2*nx])
        fx=F(:,1:2:end); fy=F(:,2:2:end);
    elseif isnumeric(F) && isequal(size(F),[2*ny,nx])
        fx=F(1:2:end,:); fy=F(2:2:end,:);
    end
end
if isempty(fx) || isempty(fy)
    error(['Could not decode SWAN FORCE vector. Inspect swan_fields.mat and ', ...
           'adapt orientForce() for this SWAN build.']);
end
fx=orientField(fx,ny,nx,'FORCE-x');
fy=orientField(fy,ny,nx,'FORCE-y');
end

function c=phaseSpeed(T,h,g)
% Linear-wave phase speed from sigma^2=g*k*tanh(k*h), vectorized depth.
sig=2*pi/T; h=max(h,0.05); k=max(sig.^2/g,sig./sqrt(g*h));
for n=1:40
    kh=k.*h; th=tanh(kh); sech2=1-th.^2;
    f=g*k.*th-sig.^2;
    fp=g*(th+k.*h.*sech2);
    dk=f./max(fp,1e-12); k=max(1e-8,k-dk);
    if max(abs(dk(:)))<1e-10, break; end
end
c=sig./k;
end

function s=setdef(s,n,v)
if ~isfield(s,n) || isempty(s.(n)), s.(n)=v; end
end
