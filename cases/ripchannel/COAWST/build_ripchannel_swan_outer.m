function summary = build_ripchannel_swan_outer(funwaveInput,varargin)
%BUILD_RIPCHANNEL_SWAN_OUTER Build a coarse, enlarged SWAN-only nesting run.
%
% summary = build_ripchannel_swan_outer('/path/to/FUNWAVE/input.txt', ...
%   'Out','/path/to/SWAN_outer', 'AlongshoreFactor',4, ...
%   'AlongshoreCoarsen',4);
%
% The outer SWAN grid retains the FUNWAVE x-grid and extends the y-domain
% symmetrically about the original domain centre. The default outer length
% is four times the original Ly (i.e. 1.5*Ly added at each end), and dy is
% multiplied by four. The original FUNWAVE domain is written as an NGRID
% nest; NESTOUT then writes 2-D spectra around its complete perimeter.
%
% Run the generated file with SWAN 41.51 (or compatible):
%   swanrun -input swan_outer_ripchannel
%
% After successful completion, use ripchannel_nest.bnd as NestBoundaryFile
% when calling build_coawst_case for the inner coupled ROMS/SWAN run.

p = inputParser;
p.FunctionName = mfilename;
addRequired(p,'funwaveInput',@(v)(ischar(v)||isstring(v))&&isscalar(string(v)));
addParameter(p,'Out','swan_outer_ripchannel',@(v)(ischar(v)||isstring(v))&&isscalar(string(v)));
addParameter(p,'swanrun','~/software/SWAN-41.51-Linux/bin/swanrun',@(v)(ischar(v)||isstring(v))&&isscalar(string(v)));
addParameter(p,'swanexe','~/software/SWAN-41.51-Linux/bin/swan.exe',@(v)(ischar(v)||isstring(v))&&isscalar(string(v)));
addParameter(p,'mpi',1,@(v)isnumeric(v)&&isscalar(v)&&v>0);
addParameter(p,'BathyFile','',@(v)(ischar(v)||isstring(v))&&isscalar(string(v)));
addParameter(p,'AlongshoreFactor',4,@(v)isnumeric(v)&&isscalar(v)&&isfinite(v)&&v>1);
addParameter(p,'AlongshoreCoarsen',4,@(v)isnumeric(v)&&isscalar(v)&&isfinite(v)&&v>=1);
addParameter(p,'Hmin',0.20,@(v)isnumeric(v)&&isscalar(v)&&v>0);
addParameter(p,'Gamma',3.3,@(v)isnumeric(v)&&isscalar(v)&&v>0);
addParameter(p,'ReferenceDepth',9.0,@(v)isnumeric(v)&&isscalar(v)&&v>0);
addParameter(p,'Fmin',0.04,@(v)isnumeric(v)&&isscalar(v)&&v>0);
addParameter(p,'Fmax',0.25,@(v)isnumeric(v)&&isscalar(v)&&v>0);
addParameter(p,'FunwaveNfreq',1125,@(v)isnumeric(v)&&isscalar(v)&&v>=1&&v==floor(v));
addParameter(p,'Ntheta',25,@(v)isnumeric(v)&&isscalar(v)&&v>=1&&v==floor(v));
addParameter(p,'NDir',25,@(v)isnumeric(v)&&isscalar(v)&&v>=3&&v==floor(v));
addParameter(p,'SectorHalfWidthSigma',4,@(v)isnumeric(v)&&isscalar(v)&&v>0);
addParameter(p,'GammaBJ',0.73,@(v)isnumeric(v)&&isscalar(v)&&v>0);
addParameter(p,'AlphaBJ',1.0,@(v)isnumeric(v)&&isscalar(v)&&v>0);
addParameter(p,'Verbose',true,@(v)islogical(v)&&isscalar(v));
parse(p,funwaveInput,varargin{:});
a = p.Results;

inputPath = char(funwaveInput);
if ~isfile(inputPath), error('FUNWAVE input not found: %s',inputPath); end
fw = readFunwave(inputPath);
required = {'mglob','nglob','dx','dy','hmo','freqpeak'};
for k=1:numel(required)
    if ~isfield(fw,required{k})
        error('Missing FUNWAVE key %s in %s',required{k},inputPath);
    end
end
if any([fw.dx fw.dy fw.hmo fw.freqpeak] <= 0)
    error('FUNWAVE DX, DY, Hmo and FreqPeak must be positive.');
end
nx = round(fw.mglob)+1;
ny = round(fw.nglob)+1;
if nx<3 || ny<3 || fw.mglob~=round(fw.mglob) || fw.nglob~=round(fw.nglob)
    error('Mglob/Nglob must be integer grid intervals and produce at least 3 points.');
end
bathPath = char(a.BathyFile);
if isempty(bathPath)
    if ~isfield(fw,'depth_file'), error('DEPTH_FILE is missing from FUNWAVE input.'); end
    bathPath = resolveDepthFile(inputPath,fw.depth_file);
end
if ~isfile(bathPath), error('Bathymetry not found: %s',bathPath); end
h = readmatrix(bathPath,'FileType','text');
if ~isequal(size(h),[ny nx]) || any(~isfinite(h(:)))
    error('Depth grid must be finite and have size [%d %d]; found %s.',ny,nx,mat2str(size(h)));
end

x = (0:nx-1)*fw.dx;
yInner = (0:ny-1)'*fw.dy;
Ly = yInner(end)-yInner(1);
Lx = x(end)-x(1);
dyOuter = a.AlongshoreCoarsen*fw.dy;
LyOuterRequested = a.AlongshoreFactor*Ly;
nOuterIntervals = round(LyOuterRequested/dyOuter);
if nOuterIntervals < 2 || abs(nOuterIntervals*dyOuter-LyOuterRequested) > 1e-6*max(1,LyOuterRequested)
    error(['AlongshoreFactor*Ly must be an integer multiple of ', ...
           'AlongshoreCoarsen*DY. Adjust the factors or FUNWAVE grid.']);
end
LyOuter = nOuterIntervals*dyOuter;
yCenter = 0.5*(yInner(1)+yInner(end));
yOuter = yCenter-LyOuter/2 + (0:nOuterIntervals)'*dyOuter;
% Periodically replicate the FUNWAVE bathymetry in y, then interpolate it
% onto the extended coarse SWAN y-grid. The end row is treated periodically.
hOuter = periodicInterpY(yInner,h,yOuter);

Hs = fw.hmo;
Tp = 1/fw.freqpeak;
Dp = getFw(fw,'thetapeak',0);
spread = max(getFw(fw,'sigma_theta',10),0.2);
gammaTMA = getFw(fw,'gammatma',a.Gamma);
referenceDepth = getFw(fw,'dep_wk',a.ReferenceDepth);
fmin = getFw(fw,'freqmin',a.Fmin);
fmax = getFw(fw,'freqmax',a.Fmax);
ntotal = round(getFw(fw,'nfreq',a.FunwaveNfreq));
ntheta = round(getFw(fw,'ntheta',a.Ntheta));
if fmax<=fmin, error('Fmax must exceed Fmin.'); end
% FUNWAVE Nfreq can count discrete components (Nfreq*Ntheta); SWAN uses
% independent frequency bins. Keep the same approximation as the inner
% builder and record it explicitly in the case summary.
nfreq = max(5,round(ntotal/max(1,ntheta)));
ndir = max(9,a.NDir);
sectorHalf = min(89,max(4,a.SectorHalfWidthSigma*spread));
dirCart = mod(180-Dp,360);
dirLo = dirCart-sectorHalf;
dirHi = dirCart+sectorHalf;

out = char(a.Out);
if ~exist(out,'dir'), mkdir(out); end
bot = hOuter;
bot(~isfinite(bot) | bot<=a.Hmin) = -9999;
writeAsciiGrid(fullfile(out,'ripchannel_outer.bot'),bot);

% SWAN coordinates: x unchanged, y extended and coarsened. The NGRID nest
% is exactly the original FUNWAVE rectangle, with the original x/y extent.
date = '20000101.000000';
lines = {
    "PROJECT 'RIPCH_OUTER' '01'"
    'MODE STATIONARY'
    'SET DEPMIN 0.10 INRHOG 1 CARTESIAN'
    'COORDINATES CARTESIAN'
    %    'NSGRIDS 1 1 0'
    sprintf('CGRID REGULAR %.8f %.8f 0 %.8f %.8f %d %d &', ...
        x(1),yOuter(1),Lx,LyOuter,nx-1,nOuterIntervals)
    sprintf('  SECTOR %.5f %.5f %d %.8f %.8f %d',dirLo,dirHi,ndir,fmin,fmax,nfreq)
    sprintf('INPGRID BOTTOM REGULAR %.8f %.8f 0 %d %d %.8f %.8f EXCEPTION -9999', ...
        x(1),yOuter(1),nx-1,nOuterIntervals,fw.dx,dyOuter)
    "READINP BOTTOM 1.0 'ripchannel_outer.bot' 1 FREE"
    sprintf('BOUNDPAR1 SHAPESPEC TMA %.6f %.6f PEAK DSPR DEGREES',gammaTMA,referenceDepth)
    sprintf('BOUNDPAR2 SEGMENT IJ %d 0 %d %d CONSTANT PAR %.8f %.8f %.8f %.8f', ...
        nx-1,nx-1,nOuterIntervals,Hs,Tp,dirCart,spread)
    sprintf('BREAKING CONSTANT %.6f %.6f',a.AlphaBJ,a.GammaBJ)
    'GEN3'
    'OFF QUAD'
    'OFF WCAP'
    sprintf('NGRID ''INNER'' %.8f %.8f 0 %.8f %.8f %d %d', ...
        x(1),yInner(1),Lx,Ly,nx-1,ny-1)
    "NESTOUT 'INNER' 'ripchannel_nest.bnd'"
    "BLOCK 'COMPGRID' NOHEADER 'swan_outer_diagnostics.mat' LAY 4 HSIGN DIR DEPTH DISSURF QB FORCE"
    'PROP BSBT'
    'COMPUTE'
    'STOP'};
writeText(fullfile(out,'swan_outer_ripchannel.swn'),sprintf('%s\n',strjoin(cellfun(@char,lines,'UniformOutput',false),newline)));


lines = {
    "#!/bin/bash"
    sprintf('cm %s INPUT \\','swan_outer_ripchannel.swn')
    "sbatch --time=5760 \"
       "--job-name=SWAN \"
       "--output=SWAN   \"
    sprintf('--chdir="%s" \\',out)
    sprintf('--ntasks=%d  \\',a.mpi)
       "--cpus-per-task=1 \"
       "--mail-user=coastesthydro@gmail.com \"
       "--mail-type=BEGIN,END,FAIL       \"
    sprintf('mpirun -np %d %s', a.mpi, a.swanexe)
      };
writeText(fullfile(out,'run_swan.slurm'),sprintf('%s\n',strjoin(cellfun(@char,lines,'UniformOutput',false),newline)));

padEachSide = 0.5*(LyOuter-Ly);
summary = struct('out',out,'input',inputPath,'bathymetry',bathPath, ...
    'nx',nx,'nyInner',ny,'nyOuter',numel(yOuter),'dx',fw.dx, ...
    'dyInner',fw.dy,'dyOuter',dyOuter,'LyInner',Ly,'LyOuter',LyOuter, ...
    'padEachSide',padEachSide,'Hs',Hs,'Tp',Tp,'Dp',Dp,'spread',spread, ...
    'gammaTMA',gammaTMA,'referenceDepth',referenceDepth,'freqMin',fmin, ...
    'freqMax',fmax,'funwaveNfreq',ntotal,'funwaveNtheta',ntheta, ...
    'swanNfreq',nfreq,'swanNdir',ndir,'nestFile',fullfile(out,'ripchannel_nest.bnd'));
writeSummary(fullfile(out,'outer_swan_summary.txt'),summary);
if a.Verbose
    fprintf('Generated outer SWAN case in %s\n',out);
    fprintf('Inner FUNWAVE domain: y=[%.3f, %.3f] m, Ly=%.3f m\n',yInner(1),yInner(end),Ly);
    fprintf('Outer SWAN domain: y=[%.3f, %.3f] m, Ly=%.3f m, dy=%.3f m\n',yOuter(1),yOuter(end),LyOuter,dyOuter);
    fprintf('Padding: %.3f m south and north; inner nest file: %s\n',padEachSide,summary.nestFile);
    fprintf('Run: cd "%s" && swanrun -input swan_outer_ripchannel\n',out);
end
end

function fw=readFunwave(path)
fw=struct;
lines=regexp(fileread(path),'\r\n|\n|\r','split');
for i=1:numel(lines)
    line=regexprep(lines{i},'[!#].*$','');
    tok=regexp(strtrim(line),'^([A-Za-z][A-Za-z0-9_]*)\s*=\s*(\S+)','tokens','once');
    if isempty(tok), continue; end
    key=lower(tok{1}); value=tok{2};
    if strcmp(key,'depth_file')
        fw.depth_file=strrep(value,char(34),'');
    else
        v=str2double(regexprep(value,'[dD]([+-]?[0-9]+)$','E$1'));
        if isfinite(v), fw.(key)=v; end
    end
end
end
function path=resolveDepthFile(inputPath,depthName)
if startsWith(depthName,filesep) || ~isempty(regexp(depthName,'^[A-Za-z]:[\\/]','once'))
    path=depthName;
else
    path=fullfile(fileparts(inputPath),depthName);
end
end
function v=getFw(s,key,default)
if isfield(s,key), v=s.(key); else, v=default; end
end
function hout=periodicInterpY(y,h,yq)
% Interpolate each x-column periodically. The final source row closes the
% periodic interval; queries are wrapped into [y(1),y(end)).
period=y(end)-y(1);
if period<=0, error('FUNWAVE alongshore grid must have positive length.'); end
yqWrap=y(1)+mod(yq-y(1),period);
ys=y(:); hs=h;
% Enforce periodic closure by equating the final y row to the first.
hs(end,:)=hs(1,:);
hout=zeros(numel(yq),size(h,2));
for ix=1:size(h,2)
    hout(:,ix)=interp1(ys,hs(:,ix),yqWrap,'linear','extrap');
end
end
function writeAsciiGrid(path,A)
fid=fopen(path,'w'); if fid<0,error('Cannot write %s',path);end
c=onCleanup(@()fclose(fid));
for j=1:size(A,1), fprintf(fid,'%.8g ',A(j,:)); fprintf(fid,'\n'); end
end
function writeText(path,s)
fid=fopen(path,'w');if fid<0,error('Cannot write %s',path);end
c=onCleanup(@()fclose(fid));fprintf(fid,'%s',s);
end
function writeSummary(path,s)
fid=fopen(path,'w');if fid<0,error('Cannot write %s',path);end
c=onCleanup(@()fclose(fid));
fprintf(fid,'SWAN outer-domain nesting preprocessor\n');
fprintf(fid,'FUNWAVE input: %s\n',s.input);
fprintf(fid,'FUNWAVE bathymetry: %s\n',s.bathymetry);
fprintf(fid,'Inner grid: nx=%d, ny=%d, dx=%.6g m, dy=%.6g m\n',s.nx,s.nyInner,s.dx,s.dyInner);
fprintf(fid,'Outer grid: nx=%d, ny=%d, dx=%.6g m, dy=%.6g m\n',s.nx,s.nyOuter,s.dx,s.dyOuter);
fprintf(fid,'Inner Ly=%.6g m; outer Ly=%.6g m; symmetric pad=%.6g m each side\n',s.LyInner,s.LyOuter,s.padEachSide);
fprintf(fid,'Hs=%.6g m; Tp=%.6g s; Dp=%.6g deg; spread=%.6g deg\n',s.Hs,s.Tp,s.Dp,s.spread);
fprintf(fid,'TMA gamma=%.6g; reference depth=%.6g m\n',s.gammaTMA,s.referenceDepth);
fprintf(fid,'Frequency bounds=%.6g..%.6g Hz; FUNWAVE Nfreq=%d, Ntheta=%d\n',s.freqMin,s.freqMax,s.funwaveNfreq,s.funwaveNtheta);
fprintf(fid,'SWAN frequency bins=%d; direction bins=%d\n',s.swanNfreq,s.swanNdir);
fprintf(fid,'Nest output: %s\n',s.nestFile);
fprintf(fid,'Outer SWAN run is stationary; NESTOUT is a static 2-D spectral boundary condition.\n');
fprintf(fid,'The inner SWAN run must use BOUNDNEST1 NEST ''ripchannel_nest.bnd'' CLOSED.\n');
end
