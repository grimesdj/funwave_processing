function summary = build_coawst_case(funwaveInput,varargin);
% BUILD_COAWST_CASE Generate COAWST ROMS/SWAN files directly from FUNWAVE input.txt.
%
% summary = build_coawst_case('/path/to/case/input.txt', ...
%    'Coawst','/path/to/COAWST', 'Out','/path/to/Pilot', ...
%    'Coarsen',8,'Hours',6,'Dt',1,'Ndtfast',40);
%
% funwaveInput: reads from funwave-tvd "input.txt" file,
%         DEPTH_FILE, Mglob, Nglob, DX, DY, Hmo, FreqPeak,
%         ThetaPeak, Sigma_Theta, and spectral settings.
%         *x/y are reconstructed with x(i)=(i-1)*DX, y(j)=(j-1)*DY.
%          Requires a 2-D rectangular depth file written in MATLAB ASCII format.
% Optional 'BathyFile' overrides DEPTH_FILE when files have been moved.
%
% Coawst: path to your COAWST repository, builds input files based on rip_current test.
% OceanTemplate: optional path to a same-version ocean.in template.
% If omitted, 'Coawst' selects Projects/Rip_current/ocean_rip_current.in
% and patches it using the FUNWAVE grid and requested run settings.
% PreserveOceanInput is a legacy opt-in; leave false for automated case creation.
% Out:    path to your project directory.
% Coarsen: numeric stride to reduce COAWST (x,y) resolution.
    

p=inputParser;
p.FunctionName=mfilename;
addRequired (p,'funwaveInput',@istext);
addParameter(p,'Out','ripchannel_case',@istext);
addParameter(p,'Coawst','',@istext);
addParameter(p,'OceanTemplate','',@istext);
addParameter(p,'NestBoundaryFile','',@istext); % NESTOUT file from the outer SWAN run
addParameter(p,'PreserveOceanInput',false,@(v)islogical(v)&&isscalar(v)); % legacy opt-in only
addParameter(p,'BathyFile','',@istext);
addParameter(p,'VerticalLayers',10,@isintpos);
addParameter(p,'Coarsen',1,@isintpos);
addParameter(p,'Hours',6,@(v)isintpos(v)&&v<=23);
addParameter(p,'Dt',0.2,@(v)isnumeric(v)&&isscalar(v)&&isfinite(v)&&v>0);
addParameter(p,'Ndtfast',10,@isintpos);
addParameter(p,'NtileI',2,@isintpos);
addParameter(p,'NtileJ',3,@isintpos);
addParameter(p,'Hmin',0.20,@(v)isnumeric(v)&&isscalar(v)&&v>0);
addParameter(p,'Gamma',3.3,@(v)isnumeric(v)&&isscalar(v)&&v>0);
addParameter(p,'ReferenceDepth',9.0,@(v)isnumeric(v)&&isscalar(v)&&v>0);
addParameter(p,'Fmin',0.04,@(v)isnumeric(v)&&isscalar(v)&&v>0);
addParameter(p,'Fmax',0.25,@(v)isnumeric(v)&&isscalar(v)&&v>0);
addParameter(p,'FunwaveNfreq',1125,@isintpos);
addParameter(p,'Ntheta',25,@isintpos);
addParameter(p,'Ndir',25,@isintpos);
addParameter(p,'LateralWaveInput',false,@(v)islogical(v)&&isscalar(v));
addParameter(p,'LateralBoundaryXMin',[],@(v)isempty(v)||(isnumeric(v)&&isscalar(v)&&isfinite(v))); % m
addParameter(p,'mpi',128,@(v)isnumeric(v)&&isscalar(v)&&isfinite(v));
parse(p,funwaveInput,varargin{:});
a=p.Results;

% --------------------------------------------------
%% Parse grid and wave params from funwave input.txt
% --------------------------------------------------
inputPath=char(funwaveInput);
if ~isfile(inputPath),error('FUNWAVE input not found: %s',inputPath);end
fw=readFunwave(inputPath);
requiredFw={'mglob','nglob','dx','dy','hmo','freqpeak'};
for k=1:numel(requiredFw)
    if ~isfield(fw,requiredFw{k})
        error('Missing FUNWAVE key %s in %s',requiredFw{k},inputPath);
    end
end
if fw.dx<=0 || fw.dy<=0 || fw.freqpeak<=0 || fw.hmo<=0
    error('FUNWAVE DX, DY, FreqPeak and Hmo must be positive.');
end
if fw.mglob~=round(fw.mglob) || fw.nglob~=round(fw.nglob)
    error('FUNWAVE Mglob and Nglob must be integers.');
end
% ------------------------------------------
%% Load funwave "depth_file" from input.txt
% ------------------------------------------
nx=round(fw.mglob)+1; ny=round(fw.nglob)+1;
if nx<3||ny<3,error('FUNWAVE grid is too small for a 2-D ROMS case.');end
bathPath=char(a.BathyFile);
if isempty(bathPath)
    if ~isfield(fw,'depth_file')
        error('FUNWAVE DEPTH_FILE missing. Set ''BathyFile'' explicitly.');
    end
    bathPath=resolveDepthFile(inputPath,fw.depth_file);
end
if ~isfile(bathPath),error('FUNWAVE bathymetry file not found: %s',bathPath);end
h=readmatrix(bathPath,'FileType','text');
if ~isnumeric(h) || ~ismatrix(h) || ~isequal(size(h),[ny,nx])
    error(['Bathymetry dimensions %s differ from expected [%d %d]. ', ...
           'Check Mglob/Nglob indexing and DEPTH_FILE.'],mat2str(size(h)),ny,nx);
end
if any(~isfinite(h(:)))
    error('FUNWAVE bathymetry contains non-finite values.');
end
x=(0:nx-1)*fw.dx; y=(0:ny-1)'*fw.dy;
Hs=fw.hmo; Tp=1/fw.freqpeak;
Dp=getFw(fw,'thetapeak',0);
spread=getFw(fw,'sigma_theta',10);
% use reduced grid size if desired:
idxX=1:a.Coarsen:numel(x); idxY=1:a.Coarsen:numel(y);
x=x(idxX);y=y(idxY);h=h(idxY,idxX);
if numel(x)<3 || numel(y)<3,error('Coarsened grid is too small.');end
dx=median(diff(x));dy=median(diff(y));
if any(abs(diff(x)-dx)>max(1e-5,1e-7*dx)) || ...
   any(abs(diff(y)-dy)>max(1e-5,1e-7*dy))
    error('Coarsened grid is not uniform.');
end
out=char(a.Out);if ~exist(out,'dir'),mkdir(out);end
% Keep the supplied output path; MATLAB resolves relative paths from pwd.

% ------------------------------------------------------
%% Save ROMS grid and pre-fill struct for coawst.in file
% ------------------------------------------------------
writeGrid(fullfile(out,'ripchannel_grid.nc'),x,y,h,a.Hmin);
wave=writeSwan(out,x,y,h,Hs,Tp,Dp,spread,fw,a);
par=struct('Lm',numel(x),'Mm',numel(y),'N',a.VerticalLayers,'dt',a.Dt,'ndtfast',a.Ndtfast, ...
 'ntimes',round(a.Hours*3600/a.Dt),'navg',round(30/a.Dt), ...
 'nrst',round(3600/a.Dt),'nhis',round(300/a.Dt), ...
 'ntilei',a.NtileI,'ntilej',a.NtileJ);
if abs(par.navg*a.Dt-30)>1e-8 || ...
   abs(par.ntimes*a.Dt-a.Hours*3600)>1e-8
    error('Dt must divide both 30 seconds and the simulation duration exactly.');
end

% -------------------------------------------------------------------
%% Generate ripchannel_ocean.in from the COAWST Rip_current template
% -------------------------------------------------------------------
% No case-specific ripchannel_ocean.in is required.  The stock
% Rip_current ocean input is the template; grid dimensions, vertical
% layers, run duration, timestep, averaging intervals, filenames, and
% configured boundary conditions are patched for the current FUNWAVE case.
source=char(a.OceanTemplate);
if a.PreserveOceanInput && isempty(source)
 error(['PreserveOceanInput=true is a legacy opt-in and requires an ', ...
        'explicit OceanTemplate. Normal workflow should leave it false.']);
end
if isempty(source) && ~isempty(char(a.Coawst))
 source=fullfile(char(a.Coawst),'Projects','Rip_current','ocean_rip_current.in');
end
if isempty(source)
 error(['A COAWST ocean input template is required. Supply ''Coawst'', ', ...
        'path/to/COAWST (recommended) or ''OceanTemplate'',path/to/ocean.in.']);
end
if ~isfile(source),error('Ocean template does not exist: %s',source);end
oceanOut=fullfile(out,'ripchannel_ocean.in');
npSWAN = floor(a.mpi/8);
npROMS = a.mpi-npSWAN;
if npROMS ~= par.ntilei*par.ntilej
    fac        = factor(npROMS);
    Nfac       = length(fac);
    ntilei     = prod(fac(1:round(Nfac/2)));
    par.ntilei = ntilei;
    par.ntilej = npROMS./par.ntilei;
end
if a.PreserveOceanInput
 % Legacy behavior: copy an already configured case input without edits.
 if ~strcmp(canonicalPath(source),canonicalPath(oceanOut))
  copyfile(source,oceanOut,'f');
 end
else
 s=fileread(source);
 s=patchOcean(s,par);
 if ~isempty(char(a.Coawst))
  vi=fullfile(char(a.Coawst),'ROMS','External','varinfo.yaml');
  if isfile(vi),s=replaceParam(s,'VARNAME',vi);end
 end
 writeText(oceanOut,s);
end
% Copy the NESTOUT spectra from the outer SWAN-only calculation.
if ~isempty(char(a.NestBoundaryFile))
 nestSource=char(a.NestBoundaryFile);
 if ~isfile(nestSource),
     fprintf('\n!!Warning!!\n SWAN nest boundary file not found: %s\n',nestSource);
     nestDest=nestSource;
 else
     nestDest=fullfile(out,'ripchannel_nest.bnd');
 end
 %
 if ~strcmp(canonicalPath(nestSource),canonicalPath(nestDest))
     copyfile(nestSource,nestDest,'f');
 end
end

% Copy the CPP header and update the coupling input filenames for this case.
root=fileparts(mfilename('fullpath'));
headerSource=fullfile(root,'ripchannel.h');
if ~isfile(headerSource),error('Required starter file missing: %s',headerSource);end
copyfile(headerSource,fullfile(out,'ripchannel.h'),'f');
couplingSource=fullfile(root,'coupling_ripchannel.in');
if ~isfile(couplingSource),error('Required starter file missing: %s',couplingSource);end
cpl=fileread(couplingSource);
cpl=replaceParam(cpl,'WAV_name','swan_ripchannel.in');
cpl=replaceParam(cpl,'OCN_name','ripchannel_ocean.in');
cpl=replaceParam(cpl,'NnodesWAV',num2str(npSWAN));
cpl=replaceParam(cpl,'NnodesOCN',num2str(npROMS));
writeText(fullfile(out,'coupling_ripchannel.in'),cpl);
lines={sprintf('FUNWAVE input: %s',inputPath),...
 sprintf('FUNWAVE DEPTH_FILE: %s',bathPath),...
 sprintf('FUNWAVE interior grid: %d x %d; %.4f x %.4f m',numel(x),numel(y),dx,dy),...
 sprintf('ROMS rho grid including ghost points: %d x %d; N=%d',numel(x)+2,numel(y)+2,a.VerticalLayers),...
 sprintf('ROMS DT=%g, NDTFAST=%d, NAVG=%d (30 s)',a.Dt,a.Ndtfast,par.navg),...
 sprintf('Full duration %d hours, NTIMES=%d',a.Hours,par.ntimes),...
 sprintf('Wave Hs=%g, Tp=%g, Dp=%g, spread=%g deg',Hs,Tp,Dp,spread),...
 sprintf('GammaTMA=%g, reference depth=%g',wave.gamma_tma,wave.reference_depth),...
 sprintf('Frequency bounds=%g..%g Hz; FUNWAVE Nfreq=%d, Ntheta=%d',...
 wave.freq_min,wave.freq_max,wave.funwave_nfreq_total,wave.funwave_ntheta),...
 sprintf('SWAN frequency bins=%d, directional bins=%d, sector=[%g,%g] deg',...
 wave.swan_nfreq,wave.swan_dir_bins,wave.sector_bounds),...
 sprintf('ROMS ocean input generated from template: %s',source),...
 'ROMS grid dimensions, N, timing and output intervals patched from this case.',...
 'SWAN input uses nested spectral boundary data from the outer SWAN run.',...
 'WARNING: SCRIP coupling weights are NOT generated.',...
 'WARNING: Validate complete ROMS input with local COAWST revision.',...
 'WARNING: SWAN output is not an actual 30-s temporal average.'};
writeText(fullfile(out,'case_summary.txt'),sprintf('%s\n',strjoin(lines,newline)));
summary=struct('input',inputPath,'bathymetry',bathPath,'out',out,'nx',numel(x),'ny',numel(y),'dx',dx,'dy',dy,...
 'Hs',Hs,'Tp',Tp,'Dp',Dp,'spread',spread,'roms',par,'swan',wave,...
 'nestBoundaryFile',char(a.NestBoundaryFile),'preserveOceanInput',a.PreserveOceanInput, ...
 'oceanTemplate',source,'oceanInput',fullfile(out,'ripchannel_ocean.in'));
fprintf('Generated: %s\n%s\n',out,fileread(fullfile(out,'case_summary.txt')));


%% Write a slurm submit command:
lines = {
    "#!/bin/bash"
    "sbatch --time=5760 \"
    "--job-name=COAWST \"
    "--output=COAWST   \"
    sprintf('--chdir="%s" \\',out)
    sprintf('--ntasks=%d  \\',a.mpi)
       "--cpus-per-task=1 \"
       "--mail-user=coastesthydro@gmail.com \"
       "--mail-type=BEGIN,END,FAIL       \"
    sprintf('mpirun -n %d coawst env /scratch/grimesdj/software/coawstM %s',a.mpi, 'coupling_ripchannel.in')
      };

writeText(fullfile(out,'run_coawst.slurm'),sprintf('%s\n',strjoin(cellfun(@char,lines,'UniformOutput',false),newline)));

end




function tf=istext(v)
tf=(ischar(v)||isstring(v))&&isscalar(string(v));
end
function tf=isintpos(v)
tf=isnumeric(v)&&isscalar(v)&&isfinite(v)&&v>=1&&v==floor(v);
end
function val=scalarDefault(s,k,default)
if isfield(s,k), tmp=s.(k);val=double(tmp(1));else,val=default;end
end
function writeGrid(path,x,y,depth,hmin)
% MATLAB NetCDF dimensions are supplied xi,eta; on disk they appear eta,xi.
% This preserves the Python script's [eta,xi] grid layout in NetCDF readers.
if isfile(path),delete(path);end
nx=numel(x);ny=numel(y);dx=median(diff(x));dy=median(diff(y));
xr=[x(1)-dx,x,x(end)+dx];yr=[y(1)-dy;y;y(end)+dy];
[X,Y]=meshgrid(xr,yr);
wet=isfinite(depth)&depth>hmin;
H=zeros(ny+2,nx+2);
H(2:end-1,2:end-1)=max(depth,hmin);
H(2:end-1,1)=H(2:end-1,2);H(2:end-1,end)=H(2:end-1,end-1);
H(1,:)=H(end-1,:);H(end,:)=H(2,:);
M=zeros(size(H));M(2:end-1,2:end-1)=wet;
M(2:end-1,1)=M(2:end-1,2);M(2:end-1,end)=M(2:end-1,end-1);
M(1,:)=M(end-1,:);M(end,:)=M(2,:);
coords=struct;
coords.rho={X,Y};
coords.u={0.5*(X(:,1:end-1)+X(:,2:end)),0.5*(Y(:,1:end-1)+Y(:,2:end))};
coords.v={0.5*(X(1:end-1,:)+X(2:end,:)),0.5*(Y(1:end-1,:)+Y(2:end,:))};
coords.psi={0.25*(X(1:end-1,1:end-1)+X(2:end,1:end-1)+X(1:end-1,2:end)+X(2:end,2:end)), ...
 0.25*(Y(1:end-1,1:end-1)+Y(2:end,1:end-1)+Y(1:end-1,2:end)+Y(2:end,2:end))};
for kind={'rho','u','v','psi'}
 k=kind{1};xy=coords.(k);
 putGrid(path,['x_' k],xy{1},k);putGrid(path,['y_' k],xy{2},k);
 putGrid(path,['lon_' k],xy{1}/111000,k);
 putGrid(path,['lat_' k],xy{2}/111000,k);
end
putGrid(path,'h',H,'rho');
% Native 3D hraw (bath,eta_rho,xi_rho) in NetCDF viewers.
nccreate(path,'hraw','Dimensions',{'xi_rho',nx+2,'eta_rho',ny+2,'bath',1},'Datatype','double');
ncwrite(path,'hraw',permute(H,[2 1 3]));
putGrid(path,'f',zeros(size(H)),'rho');
putGrid(path,'pm',ones(size(H))/dx,'rho');
putGrid(path,'pn',ones(size(H))/dy,'rho');
putGrid(path,'angle',zeros(size(H)),'rho');
putGrid(path,'mask_rho',M,'rho');
putGrid(path,'mask_u',M(:,1:end-1).*M(:,2:end),'u');
putGrid(path,'mask_v',M(1:end-1,:).*M(2:end,:),'v');
putGrid(path,'mask_psi',M(1:end-1,1:end-1).*M(2:end,1:end-1).*M(1:end-1,2:end).*M(2:end,2:end),'psi');
putGrid(path,'dmde',zeros(size(H)),'rho');
putGrid(path,'dndx',zeros(size(H)),'rho');
nccreate(path,'xl','Dimensions',{'bath',1},'Datatype','double');ncwrite(path,'xl',x(end)-x(1));
nccreate(path,'el','Dimensions',{'bath',1},'Datatype','double');ncwrite(path,'el',dy*ny);
ncwriteatt(path,'/','spherical','F');
ncwriteatt(path,'/','title','Cartesian ROMS grid interpolated from FUNWAVE rip channel');
ncwriteatt(path,'/','note','ROMS interior rho points match FUNWAVE; one ghost row/column on each side.');
end
function putGrid(path,name,field,kind)
[ny,nx]=size(field);
dims={['xi_' kind],nx,['eta_' kind],ny};
nccreate(path,name,'Dimensions',dims,'Datatype','double');
ncwrite(path,name,field');
end
function fw=readFunwave(path)
% Read numeric and path-valued FUNWAVE KEY=value entries.
fw=struct;
lines=regexp(fileread(path),'\r\n|\n|\r','split');
for i=1:numel(lines)
    l=regexprep(lines{i},'[!#].*$','');
    t=regexp(strtrim(l),'^([A-Za-z][A-Za-z0-9_]*)\s*=\s*(\S+)','tokens','once');
    if isempty(t),continue;end
    name=lower(t{1});val=t{2};
    if strcmp(name,'depth_file')
        fw.depth_file=strrep(val,char(34),'');
        continue
    end
    v=str2double(regexprep(val,'[dD]([+-]?[0-9]+)$','E$1'));
    if isfinite(v),fw.(name)=v;end
end
end

function path=resolveDepthFile(inputPath,depthName)
% FUNWAVE treats relative DEPTH_FILE paths as relative to run directory.
% Return the intended path even if missing, for a useful error message.
if startsWith(depthName,filesep) || ...
        ~isempty(regexp(depthName,'^[A-Za-z]:[\\/]','once'))
    path=depthName;
else
    path=fullfile(fileparts(inputPath),depthName);
end
end

function value=getFw(fw,key,default)
if isfield(fw,key),value=fw.(key);else,value=default;end
end
function wave=writeSwan(out,x,y,depth,Hs,Tp,Dp,spread,fw,a)
fmin=getFw(fw,'freqmin',a.Fmin);fmax=getFw(fw,'freqmax',a.Fmax);
gamma=getFw(fw,'gammatma',a.Gamma);
ntotal=round(getFw(fw,'nfreq',a.FunwaveNfreq));
ntheta=round(getFw(fw,'ntheta',a.Ntheta));
if ntheta<1,error('Ntheta must be positive');end
nfreq=max(5,round(ntotal/ntheta));ndir=max(9,a.Ndir);
spread=max(spread,0.2);
sectorhalf=min(89,max(4,4*spread));center=mod(180-Dp,360);
lo=center-sectorhalf;hi=center+sectorhalf;
reference_depth=getFw(fw,'dep_wk',a.ReferenceDepth);
date='20000101.000000';fin=sprintf('20000101.%02d0000',a.Hours);
nx=numel(x);ny=numel(y);dx=median(diff(x));dy=median(diff(y));
% Use a SWAN NESTOUT boundary file when supplied. It contains 2-D spectra
% around all four edges of the inner FUNWAVE domain and replaces BOUNDPAR.
if isempty(char(a.NestBoundaryFile))
 boundaryLines={...
  sprintf('BOUNDPAR1 SHAPESPEC TMA %.4f %.3f PEAK DSPR DEGREES',gamma,reference_depth),...
  sprintf('BOUNDPAR2 SEGMENT IJ %d 0 %d %d CONSTANT PAR %.5f %.5f %.5f %.5f',nx-1,nx-1,ny-1,Hs,Tp,center,spread)};
else
 boundaryLines={"BOUNDNEST1 NEST 'ripchannel_nest.bnd' CLOSED"};
end
lines={...
 "PROJECT 'RIPCHANNEL' '01'",...
 'MODE NONSTATIONARY TWODIMENSIONAL',...
 'SET DEPMIN 0.10 INRHOG 1 CARTESIAN',...
 'COORDINATES CARTESIAN',...
 'NSGRIDS 1 1 0',...
 sprintf('CGRID REGULAR %.6f %.6f 0 %.6f %.6f %d %d &',x(1),y(1),x(end)-x(1),y(end)-y(1),nx-1,ny-1),...
 sprintf('      SECTOR %.4f %.4f %d %.6f %.6f %d',lo,hi,ndir,fmin,fmax,nfreq),...
 sprintf('INPGRID BOTTOM REGULAR %.6f %.6f 0 %d %d %.6f %.6f EXCEPTION -9999',x(1),y(1),nx-1,ny-1,dx,dy),...
 "READINP BOTTOM 1.0 'ripchannel.bot' 1 FREE",...
 sprintf('INPGRID CURRENT REGULAR %.6f %.6f 0 %d %d %.6f %.6f &',x(1),y(1),nx-1,ny-1,dx,dy),...
 sprintf('   NONSTAT %s 30 SEC %s',date,fin),...
 sprintf('INPGRID WLEV REGULAR %.6f %.6f 0 %d %d %.6f %.6f &',x(1),y(1),nx-1,ny-1,dx,dy),...
 sprintf('   NONSTAT %s 30 SEC %s',date,fin),...
 boundaryLines{:},...
 'BREAKING CONSTANT 1.0 0.73',...
 'GEN3',...
 'OFF QUAD',...
 "BLOCK 'COMPGRID' NOHEADER 'swan_diagnostics.mat' LAY 4 HSIGN DIR DEPTH DISSURF QB FORCE &",...
 sprintf('  OUTPUT %s 30 SEC',date),...
 'PROP BSBT',...
 sprintf('COMPUTE NONSTATIONARY %s 10 SEC %s',date,fin),...
 'STOP'};
lines=cellfun(@char,lines,'UniformOutput',false);
writeText(fullfile(out,'swan_ripchannel.in'),sprintf('%s\n',strjoin(lines,newline)));
bot=depth;bot(~isfinite(bot)|bot<=a.Hmin)=-9999;
fid=fopen(fullfile(out,'ripchannel.bot'),'w');if fid<0,error('Cannot write SWAN bottom');end
cl=onCleanup(@()fclose(fid));
for j=1:size(bot,1),fprintf(fid,'%.7f ',bot(j,:));fprintf(fid,'\n');end
wave=struct('gamma_tma',gamma,'reference_depth',reference_depth,...
 'freq_min',fmin,'freq_max',fmax,'funwave_nfreq_total',ntotal,...
 'funwave_ntheta',ntheta,'swan_nfreq',nfreq,...
 'swan_dir_bins',ndir,'sector_bounds',[lo,hi]);
end
function s=patchOcean(s,par)
keys={'TITLE','SWAN-ROMS rip-channel comparison';'MyAppCPP','RIPCHANNEL';...
 'Lm',num2str(par.Lm);'Mm',num2str(par.Mm);'N',num2str(par.N);'ND','0';...
 'Nbed','0';'NCS','0';'NNS','0';'NAT','1';'NPT','0';...
 'NtileI',num2str(par.ntilei);'NtileJ',num2str(par.ntilej);...
 'NTIMES',num2str(par.ntimes);'DT',sprintf('%.6fd0',par.dt);...
 'NDTFAST',num2str(par.ndtfast);'NTSAVG','1';...
 'NAVG',num2str(par.navg);'NRST',num2str(par.nrst);...
 'NHIS',num2str(par.nhis);'NINFO','100';'NDIA',num2str(par.navg);...
 'Vtransform','2';'Vstretching','4';'THETA_S','3.0d0';...
 'THETA_B','1.0d0';'TCLINE','5.0d0';'RHO0','1025.0d0';...
 'DCRIT','0.10d0';'GRDNAME','ripchannel_grid.nc';...
 'HISNAME','ocean_his.nc';'AVGNAME','ocean_avg.nc';...
 'RSTNAME','ocean_rst.nc';'DIANAME','ocean_dia.nc';...
 'ININAME','ocean_ini.nc';'RDRG2','0.003d0';...
 'VARNAME','ROMS/External/varinfo.yaml'};
required={'Lm','Mm','N','NTIMES','DT','NDTFAST','NAVG','GRDNAME'};
for k=1:size(keys,1)
 name=keys{k,1};val=keys{k,2};
 pat=['(?m)^(\s*' regexptranslate('escape',name) '\s*={1,2}\s*)([^!\r\n]*)([^\r\n]*)'];
 found=~isempty(regexp(s,pat,'once'));
 if ~found
  if ismember(name,required),error('Ocean template lacks required key: %s',name);end
 else
  s=regexprep(s,pat,['$1' escapeReplacement(val) ' $3'],'once');
 end
end
% ROMS LBC order west, south, east, north.
bc={'isFsur','Clo Per Cha Per';'isUbar','Clo Per Fla Per';...
    'isVbar','Clo Per Fla Per';'isUvel','Clo Per Rad Per';...
    'isVvel','Clo Per Rad Per';'isMtke','Clo Per Rad Per';...
    'isU2Sd','Clo Per Gra Per';'isV2Sd','Clo Per Gra Per';...
    'isU3Sd','Clo Per Gra Per';'isV3Sd','Clo Per Gra Per'};
for k=1:size(bc,1)
 key=bc{k,1};v=bc{k,2};
 pat=['(?m)^(\s*LBC\(' key '\)\s*={1,2}\s*)([^!\r\n]*)([^\r\n]*)'];
 s=regexprep(s,pat,['$1' v ' $3'],'once');
end
% Limit tracer LBC to temperature only, removing the example's salinity line.
pat='(?m)^(\s*LBC\(isTvar\)\s*={1,2}\s*)([^!\r\n]*)([^\r\n]*)';
s=regexprep(s,pat,'$1Clo Per Rad Per ! temperature','once');
s=regexprep(s,'(?m)^\s+[^!\r\n]+!\s*salinity[^\r\n]*(\r?\n)?','','once');
fields={'idUbar','idVbar','idFsur','idUvel','idVvel',...
 'idWamp','idWdir','idWdis','idWbrk','idW2xx','idW2xy','idW2yy'};
for k=1:numel(fields)
 pat=['(?m)^(\s*Aout\(' fields{k} '\)\s*={1,2}\s*)[FT](?=\s|$)'];
 s=regexprep(s,pat,'$1T','once');
end
s=regexprep(s,'(?m)^(\s*Aout\(idTvar\)\s*={1,2}\s*)[FT]\s+[FT]','$1T','once');
end
function s=replaceParam(s,name,val)
pat=['(?m)^(\s*' regexptranslate('escape',name) '\s*={1,2}\s*)([^!\r\n]*)'];
s=regexprep(s,pat,['$1' escapeReplacement(val)],'once');
end
function result=escapeReplacement(val)
% Escape literal $ and backslashes in regex replacement text.
result=strrep(char(val),'\','\\');result=strrep(result,'$','$$');
end

function p=canonicalPath(p)
p=char(p);
[ok,attr]=fileattrib(p);
if ok,p=attr.Name;else,p=fullfile(pwd,p);end
end
function writeText(path,s)
fid=fopen(path,'w');if fid<0,error('Cannot write %s',path);end
c=onCleanup(@()fclose(fid));fprintf(fid,'%s',s);
end



