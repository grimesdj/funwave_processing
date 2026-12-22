%% compile_WaveAverageVelocity_stats_pooled.m
% Compile one case-level record per FUNWAVE-TVD simulation.
% Statistics are later pooled by channel scale and profile class; no exact
% geometry-key grouping is used.
%
% Assumptions:
%   Urot_mean, Vrot_mean : time-mean rotational velocity [Ny,Nx]
%   Urot, Vrot           : time-dependent departures [Ny,Nx,Nt]
%   eta                  : free-surface elevation [Ny,Nx,Nt] (or [Ny,Nx])
%   dep                  : still-water depth [Ny,Nx]
%   x, y                 : coordinate vectors [m]
%
% uRip(t) is the maximum of Urot_mean+Urot over the existing channel mask
% at the bar-crest or breakpoint station. uRip and sigmaRip are its temporal
% mean and standard deviation, respectively.
%
% Width diagnostics include velocity-profile FWHM and transport-equivalent
% widths W_Q = integral(q ds)/max(q), with q the directed depth-integrated
% transport per unit width. Existing channel and feeder masks are preserved.

clearvars; close all; clc;

%% ------------------------- USER SETTINGS -----------------------------
cfg.rootDIR = '/scratch/grimesdj/ripchannel/';
cfg.CASES   = {'spreadRip','gapRip','gapRip1','highRip','highRip1'};
cfg.makePlots = true;
cfg.savePerCaseMat = true;
cfg.referenceSpreadMax = 1;       % deg; sigma_theta=1 is nominal low-spread reference
cfg.channelHalfLengthFactor = 2;   % retained current mask; methods PDF describes |y-y0| < lc
cfg.feederInnerFactor = 2.0;   % bands immediately outside channel mask
cfg.feederOuterFactor = sqrt(8);
cfg.spectralSmoothBins = 1;        % 1 = no smoothing; increase cautiously
cfg.defaultStatsDt = 30;           % s; fallback if decomposition has no time coordinate
cfg.graphicsVisible = 'on';
cfg.outputMatName = 'BulkVelocityStats.mat';

% Output folders required by the requested workflow.
cfg.matDIR     = fullfile(cfg.rootDIR,'mat_data');
cfg.caseFigDIR = fullfile(cfg.rootDIR,'case_figures');
if ~exist(cfg.matDIR,'dir'), mkdir(cfg.matDIR); end
if ~exist(cfg.caseFigDIR,'dir'), mkdir(cfg.caseFigDIR); end

% FUNWAVE helper path (for compatibility with the previous workflow).
funwavePath = '/storage/cms/grimesdj_lab/grimesdj/git/funwave/';
if exist(funwavePath,'dir'), addpath(genpath(funwavePath)); end

%% ------------------------- PROCESS RUNS -------------------------------
% RUNS = struct([]);
runCount = 0;

for icase = 1:numel(cfg.CASES)
    CASE = cfg.CASES{icase};
    caseDir = fullfile(cfg.rootDIR,CASE);
    matDir  = fullfile(caseDir,'mat_data');
    listFile = fullfile(matDir,'runs_to_process.mat');
    if ~isfile(listFile)
        warning('Skipping case %s: cannot find %s',CASE,listFile);
        continue
    end
    L = load(listFile,'run_dirs');
    if ~isfield(L,'run_dirs') || isempty(L.run_dirs)
        warning('No run_dirs in %s; skipping.',listFile);
        continue
    end
    runDirs = L.run_dirs;
    caseFigDir = fullfile(cfg.caseFigDIR,CASE);
    if cfg.makePlots && ~exist(caseFigDir,'dir'), mkdir(caseFigDir); end

    for irun = 1:numel(runDirs)
        RUN = char(runDirs{irun});
        fprintf('\n[%s] Processing %s\n',CASE,RUN);

        % Read case metadata. The previous workflow used files matching
        % *info*<RUN>.mat and stored metadata fields at the MAT-file root.
        infoFiles = dir(fullfile(matDir,['*info*' RUN '.mat']));
        if isempty(infoFiles)
            warning('No info MAT file for %s/%s; skipping.',CASE,RUN);
            continue
        end
        Sinfo = load(fullfile(infoFiles(1).folder,infoFiles(1).name));
        if isfield(Sinfo,'info') && isstruct(Sinfo.info)
            info = Sinfo.info;
        else
            info = Sinfo;
        end
        if ~isfield(info,'runName'), info.runName = RUN; end

        % Find the rotational decomposition NetCDF.
        if isfield(info,'rootMat') && ~isempty(info.rootMat)
            rotFile = fullfile(char(info.rootMat),['funwave_' RUN '_velocity_decomposition.nc']);
        else
            candidates = {fullfile(caseDir,RUN,'mat_data',['funwave_' RUN '_velocity_decomposition.nc']), ...
                          fullfile(caseDir,RUN,['funwave_' RUN '_velocity_decomposition.nc']), ...
                          fullfile(matDir,['funwave_' RUN '_velocity_decomposition.nc'])};
            rotFile = '';
            for q = 1:numel(candidates)
                if isfile(candidates{q}), rotFile = candidates{q}; break; end
            end
        end
        if ~isfile(rotFile)
            warning('Cannot find rotational decomposition for %s: %s',RUN,rotFile);
            continue
        end

        % Read fields.
        x = double(ncread(rotFile,'x')); x = x(:);
        y = double(ncread(rotFile,'y')); y = y(:);
        dep = double(ncread(rotFile,'dep'));
        Umean = double(ncread(rotFile,'Urot_mean'));
        Vmean = double(ncread(rotFile,'Vrot_mean'));
        U = double(ncread(rotFile,'Urot'));
        V = double(ncread(rotFile,'Vrot'));
        ETA = double(ncread(rotFile,'eta'));

        % Normalize shapes and check orientation (all spatial arrays [y,x]).
        [Ny,Nx] = deal(numel(y),numel(x));
        if isequal(size(Umean),[Nx Ny]), Umean=Umean.'; Vmean=Vmean.'; end
        if isequal(size(dep),[Nx Ny]), dep=dep.'; end
        if size(U,1)==Nx && size(U,2)==Ny, U=permute(U,[2 1 3]); V=permute(V,[2 1 3]); end
        if ndims(ETA)==2, ETA=repmat(ETA,1,1,size(U,3)); end
        if size(ETA,1)==Nx && size(ETA,2)==Ny, ETA=permute(ETA,[2 1 3]); end
        if size(U,3)==1 && ndims(U)==2, U=reshape(U,Ny,Nx,1); V=reshape(V,Ny,Nx,1); end
        if ~isequal(size(Umean),[Ny Nx]) || ~isequal(size(Vmean),[Ny Nx]) || ...
                ~isequal(size(dep),[Ny Nx]) || size(U,1)~=Ny || size(U,2)~=Nx || ...
                size(V,1)~=Ny || size(V,2)~=Nx || size(ETA,1)~=Ny || size(ETA,2)~=Nx
            error('Unexpected array dimensions in %s. Expected Umean/depth=[Ny,Nx], U=[Ny,Nx,Nt].',rotFile);
        end
        Nt = size(U,3);
        if size(V,3)~=Nt, error('U and V time dimensions differ in %s.',rotFile); end
        if size(ETA,3)==1 && Nt>1, ETA=repmat(ETA,1,1,Nt); end
        if size(ETA,3)~=Nt, warning('ETA time dimension differs; using first eta snapshot repeated.'); ETA=repmat(ETA(:,:,1),1,1,Nt); end

        % Metadata and decoded wave parameters.
        meta = decode_run_parameters(info.runName);
        meta.CASE = CASE; meta.RUN = RUN; meta.rotFile = rotFile;
        meta.grid = meta.gridName;
        meta.xc = getfield_default(info,'xc',NaN);
        meta.wc = getfield_default(info,'wc',NaN);
        meta.ac = getfield_default(info,'ac',NaN);
        meta.lc = getfield_default(info,'lc',NaN);
        meta.rc = getfield_default(info,'rc',NaN);
        meta.Ly = getfield_default(info,'Ly',max(y)-min(y));
        meta.hWM = getfield_default(info,'hWM',getfield_default(info,'h0',9));
        meta.x_breakpoint = getfield_default(info,'x_breakpoint',NaN);
        meta.x_shoreline_mean = mean(getfield_default(info,'x_shoreline',NaN),'omitnan');

        % Broad morphology labels replace exact geometry-key grouping.
        [meta.morphology,meta.featurePosition,meta.profileClass] = ...
            classify_rip_grid(meta.gridName);
        % Prescribed geometric convergence measures. x0=50 m is the
        % nominal zero-depth intercept in the domain description.
        meta.convergenceRatio_x0 = safe_ratio_local(meta.xc-50,meta.lc);
        meta.convergenceRatio_shoreline = safe_ratio_local( ...
            meta.xc-meta.x_shoreline_mean,meta.lc);

        % Wet mask and total (mean + eddy) wave-averaged velocity.
        H = dep + ETA;
        wet = isfinite(H) & H > 0.01;
        H(~wet) = NaN;
        Utotal = Umean + U;
        Vtotal = Vmean + V;
        for it = 1:Nt
            % Apply the instantaneous wet mask to the eddy fields and totals.
            Uraw=U(:,:,it); Vraw=V(:,:,it);
            Uraw(~wet(:,:,it))=NaN; Vraw(~wet(:,:,it))=NaN;
            U(:,:,it)=Uraw; V(:,:,it)=Vraw;
            Ut=Umean+Uraw; Vt=Vmean+Vraw;
            Ut(~wet(:,:,it))=NaN; Vt(~wet(:,:,it))=NaN;
            Utotal(:,:,it)=Ut; Vtotal(:,:,it)=Vt;
        end
        UmeanWet=Umean; VmeanWet=Vmean;
        wetMean=mean(wet,3) > 0;
        UmeanWet(~wetMean)=NaN; VmeanWet(~wetMean)=NaN;
        Hmean=mean(H,3,'omitnan');

        % Locate key cross-shore stations.
        iCrest = nearest_index(x,meta.xc);
        iBP = nearest_index(x,meta.x_breakpoint);
        xInnerTarget = 0.5*(meta.x_shoreline_mean + meta.xc);
        if ~isfinite(xInnerTarget), xInnerTarget=meta.xc; end
        iInner = nearest_index(x,xInnerTarget);
        xStations = [iInner iCrest iBP];
        stationNames = {'inner_trough','bar_crest','breakpoint'};
        y0 = meta.Ly/2;
        channelHalfLength = cfg.channelHalfLengthFactor*meta.lc;
        channelMask = abs(y-y0) <= channelHalfLength;
        if nnz(channelMask)<2
            warning('Channel mask has fewer than two y rows for %s; using nearest 3 rows.',RUN);
            [~,iyc]=min(abs(y-y0)); channelMask=max(1,iyc-1):min(Ny,iyc+1); channelMask=logical(accumarray(channelMask(:),1,[Ny 1])>0);
        end
        % Feeder bands are exactly as configured in the supplied script.
        % The configured bounds are inner=2*lc and outer=sqrt(8)*lc.
        yin1=cfg.feederInnerFactor*meta.lc; yin2=cfg.feederOuterFactor*meta.lc;
        yLowMask = (y >= y0-yin2) & (y < y0-yin1);
        yHighMask= (y > y0+yin1) & (y <= y0+yin2);
        if nnz(yLowMask)<1 || nnz(yHighMask)<1
            warning('Adjacent feeder bands empty for %s; using nearest rows outside channel.',RUN);
            yLowMask = y < y0-channelHalfLength & y >= y0-channelHalfLength-2*median(diff(y));
            yHighMask= y > y0+channelHalfLength & y <= y0+channelHalfLength+2*median(diff(y));
        end
        if nnz(yLowMask)<1 || nnz(yHighMask)<1
            warning('Feeder bands still unavailable for %s; feeder profile will be NaN.',RUN);
        end

        % 1) Maximum rip-channel cross-shore velocity time series.
        UcrestChannel = reshape(Utotal(channelMask,iCrest,:),nnz(channelMask),Nt);
        UBPChannel = reshape(Utotal(channelMask,iBP,:),nnz(channelMask),Nt);
        uRip_t_crest = max(UcrestChannel,[],1,'omitnan').';
        uRip_t_BP = max(UBPChannel,[],1,'omitnan').';
        uRip = mean(uRip_t_crest,'omitnan');
        sigmaRip = std(uRip_t_crest,0,'omitnan');
        uRip_BP = mean(uRip_t_BP,'omitnan');
        sigmaRip_BP = std(uRip_t_BP,0,'omitnan');
        [timeSec,dtStats] = get_output_time(rotFile,Nt,info,cfg.defaultStatsDt);
        [P_uRip_t,fRip] = temporal_psd(uRip_t_crest,dtStats);
        [P_uRip_BP_t,~] = temporal_psd(uRip_t_BP,dtStats);

        % 2) Mean rip-jet profiles (total wave-averaged U) at crest and BP.
        uRip_vs_y_crest = squeeze(mean(Utotal(:,iCrest,:),3,'omitnan'));
        uRip_vs_y_BP = squeeze(mean(Utotal(:,iBP,:),3,'omitnan'));
        if isrow(uRip_vs_y_crest), uRip_vs_y_crest=uRip_vs_y_crest(:); end
        if isrow(uRip_vs_y_BP), uRip_vs_y_BP=uRip_vs_y_BP(:); end

        % 3) Feeder-current profile: low-y mean V minus high-y mean V.
        if nnz(yLowMask)>0 && nnz(yHighMask)>0
            Vlow_x_t = squeeze(mean(Vtotal(yLowMask,:,:),1,'omitnan'));
            Vhigh_x_t= squeeze(mean(Vtotal(yHighMask,:,:),1,'omitnan'));
            if isvector(Vlow_x_t), Vlow_x_t=reshape(Vlow_x_t,Nx,Nt); end
            if isvector(Vhigh_x_t), Vhigh_x_t=reshape(Vhigh_x_t,Nx,Nt); end
            vFeeder_x_t = Vlow_x_t - Vhigh_x_t;
            vFeeder_vs_x = mean(vFeeder_x_t,2,'omitnan');
        else
            Vlow_x_t=nan(Nx,Nt); Vhigh_x_t=nan(Nx,Nt);
            vFeeder_x_t=nan(Nx,Nt); vFeeder_vs_x=nan(Nx,1);
        end

        % 4) Widths and transport-weighted depths. The existing FWHM
        % diagnostics are retained exactly; new transport widths are computed
        % independently from directed depth-integrated transport profiles.
        dyWeights = coordinate_widths(y);
        dxWeights = coordinate_widths(x);

        % Offshore-directed rip transport at bar crest and breakpoint.
        qRipY_crest_t  = H(:,iCrest,:) .* max(Utotal(:,iCrest,:),0);
        hqRipY_crest_t = H(:,iCrest,:).^2 .* max(Utotal(:,iCrest,:),0);
        qRipY_BP_t     = H(:,iBP,:) .* max(Utotal(:,iBP,:),0);
        hqRipY_BP_t    = H(:,iBP,:).^2 .* max(Utotal(:,iBP,:),0);
        % Also retain signed and onshore-directed section transport. The
        % legacy Qrip_crest below is offshore-only, not a signed net flux.
        qRipY_signed_crest_t = H(:,iCrest,:) .* Utotal(:,iCrest,:);
        qRipY_onshore_crest_t = H(:,iCrest,:) .* max(-Utotal(:,iCrest,:),0);
        qRipY_crest  = mean(qRipY_crest_t,3,'omitnan');
        hqRipY_crest = mean(hqRipY_crest_t,3,'omitnan');
        qRipY_BP     = mean(qRipY_BP_t,3,'omitnan');
        hqRipY_BP    = mean(hqRipY_BP_t,3,'omitnan');
        qRipY_signed_crest = mean(qRipY_signed_crest_t,3,'omitnan');
        qRipY_onshore_crest = mean(qRipY_onshore_crest_t,3,'omitnan');

        % Restrict rip transport statistics to the SAME channelMask used
        % for uRip(t); this does not alter the user's channel-mask bounds.
        yRip = y(channelMask);
        dyRip = dyWeights(channelMask);
        qRipCrest = qRipY_crest(channelMask);
        hqRipCrest = hqRipY_crest(channelMask);
        qRipBP = qRipY_BP(channelMask);
        hqRipBP = hqRipY_BP(channelMask);
        Qrip_crest = sum(qRipCrest(:).*dyRip(:),'omitnan'); % offshore-only
        Qrip_BP    = sum(qRipBP(:).*dyRip(:),'omitnan');
        qRipSignedChannel = qRipY_signed_crest(channelMask);
        qRipOnshoreChannel = qRipY_onshore_crest(channelMask);
        Qrip_net_crest = sum(qRipSignedChannel(:).*dyRip(:),'omitnan');
        Qrip_onshore_crest = sum(qRipOnshoreChannel(:).*dyRip(:),'omitnan');
        Hr_crest = safe_weighted_mean(hqRipCrest,dyRip,qRipCrest);
        Hr_BP    = safe_weighted_mean(hqRipBP,dyRip,qRipBP);
        WripY_transport_crest = equivalent_transport_width(yRip,qRipCrest);
        WripY_transport_BP    = equivalent_transport_width(yRip,qRipBP);

        % Feeder transport profiles use the EXISTING yLowMask/yHighMask.
        % Low-y feeder is directed +y; high-y feeder is directed -y.
        [qLowX,hqLowX]   = band_transport_profile(H,Vtotal,yLowMask,+1,Nx,Nt);
        [qHighX,hqHighX] = band_transport_profile(H,Vtotal,yHighMask,-1,Nx,Nt);
        qFeederX  = qLowX + qHighX;
        hqFeederX = hqLowX + hqHighX;
        Qfeeder = sum(qFeederX(:).*dxWeights(:),'omitnan');
        Hf = safe_weighted_mean(hqFeederX,dxWeights,qFeederX);
        WfeederX_transport = equivalent_transport_width(x,qFeederX);

        % Preserve the original FWHM measures and all user-defined masks.
        WripY_crest = fwhm_about_peak(y,uRip_vs_y_crest,y0,true,meta.Ly);
        WripY_BP = fwhm_about_peak(y,uRip_vs_y_BP,y0,true,meta.Ly);
        WfeederX = fwhm_about_peak(x,vFeeder_vs_x,NaN,false,NaN);

        % Geometry is diagnostic only; it is not applied to Uscale or cRip.
        geometryWidthRatio = WfeederX / WripY_crest;
        % Sole transport-equivalent width ratio used downstream: feeder / rip.
        geometryWidthRatio_transport = WfeederX_transport / WripY_transport_crest;
        geometryDepthRatio = Hf / Hr_crest;
        % Depth x FWHM width ratio is an approximate cross-sectional-area
        % ratio. The transport-equivalent width ratio already includes H
        % through q=H|u| and must NOT be multiplied by H again.
        geometryDepthWidthRatio = (Hf*WfeederX) / (Hr_crest*WripY_crest);
        geometryTransportRatio = geometryWidthRatio_transport;
        % Transport-area ratio: (H_feeder W_feeder,Q)/(H_rip W_rip,Q).
        geometryAreaRatio_transport = safe_ratio_local( ...
            Hf*WfeederX_transport,Hr_crest*WripY_transport_crest);
        if isfinite(Qrip_crest) && Qrip_crest>0
            transportClosure = Qfeeder / Qrip_crest; % legacy positive-part closure
        else
            transportClosure = NaN;
        end
        if isfinite(Qrip_net_crest) && Qrip_net_crest>0
            transportClosureNet = Qfeeder / Qrip_net_crest;
        else
            transportClosureNet = NaN;
        end
        % Transport-effective speeds; these are distinct from pointwise
        % maxima and are defined to close the measured section transports.
        uFeeder_transport = safe_ratio_local( ...
            Qfeeder,Hf*WfeederX_transport);
        uRip_transport = safe_ratio_local( ...
            Qrip_crest,Hr_crest*WripY_transport_crest);
        uFeeder_peak = max(vFeeder_vs_x,[],'omitnan');

        % 4) Domain-integrated depth-weighted mean and eddy kinetic energy.
        dx = coordinate_widths(x); dy = coordinate_widths(y);
        area = dy(:)*dx(:).';
        mkeGrid = 0.5*Hmean.*(UmeanWet.^2+VmeanWet.^2);
        ekeGrid = 0.5*mean(H.*(U.^2+V.^2),3,'omitnan');
        domainMKE = sum(mkeGrid.*area,'all','omitnan');
        domainEKE = sum(ekeGrid.*area,'all','omitnan');
        domainKE = domainMKE + domainEKE;
        areaTotal = sum(area,'all');
        domainMKE_areaMean = domainMKE/areaTotal;
        domainEKE_areaMean = domainEKE/areaTotal;

        % Useful regional KE fractions: channel, ambient, and inner/outer bands.
        domainEddyRMS = sqrt(mean(U.^2+V.^2,3,'omitnan'));
        channelMKE = sum(mkeGrid(channelMask,:).*area(channelMask,:),'all','omitnan');
        channelEKE = sum(ekeGrid(channelMask,:).*area(channelMask,:),'all','omitnan');

        % 5) Alongshore spectra at inner trough, bar crest, breakpoint.
        % For each variable, retain mean-field and time-averaged eddy spectra.
        alongSpec = struct([]);
        for is = 1:3
            ix = xStations(is);
            [SUmean,ky] = spatial_psd_1d(y,UmeanWet(:,ix),true,meta.Ly,cfg.spectralSmoothBins);
            [SVmean,~]  = spatial_psd_1d(y,VmeanWet(:,ix),true,meta.Ly,cfg.spectralSmoothBins);
            [SUeddy,~]  = spatial_psd_1d(y,reshape(U(:,ix,:),Ny,Nt),true,meta.Ly,cfg.spectralSmoothBins);
            [SVeddy,~]  = spatial_psd_1d(y,reshape(V(:,ix,:),Ny,Nt),true,meta.Ly,cfg.spectralSmoothBins);
            alongSpec(is).name=stationNames{is};
            alongSpec(is).x=x(ix); alongSpec(is).index=ix; alongSpec(is).ky=ky;
            alongSpec(is).SUmean=mean(SUmean,2,'omitnan');
            alongSpec(is).SVmean=mean(SVmean,2,'omitnan');
            alongSpec(is).SUeddy=mean(SUeddy,2,'omitnan');
            alongSpec(is).SVeddy=mean(SVeddy,2,'omitnan');
        end

        % 6) Cross-shore spectra at rip centerline and adjacent feeder rows.
        [~,iyCenter]=min(abs(y-y0));
        [~,iyLow]=min(abs(y-(y0-1.5*meta.lc)));
        [~,iyHigh]=min(abs(y-(y0+1.5*meta.lc)));
        yIndices=[iyCenter iyLow iyHigh];
        yNames={'rip_centerline','south_feeder','north_feeder'};
        crossSpec=struct([]);
        for is=1:3
            iy=yIndices(is);
            [SUmean,kx]=spatial_psd_1d(x,UmeanWet(iy,:).',false,NaN,cfg.spectralSmoothBins);
            [SVmean,~] =spatial_psd_1d(x,VmeanWet(iy,:).',false,NaN,cfg.spectralSmoothBins);
            [SUeddy,~] =spatial_psd_1d(x,reshape(U(iy,:,:),Nx,Nt),false,NaN,cfg.spectralSmoothBins);
            [SVeddy,~] =spatial_psd_1d(x,reshape(V(iy,:,:),Nx,Nt),false,NaN,cfg.spectralSmoothBins);
            crossSpec(is).name=yNames{is}; crossSpec(is).y=y(iy); crossSpec(is).index=iy; crossSpec(is).kx=kx;
            crossSpec(is).SUmean=mean(SUmean,2,'omitnan');
            crossSpec(is).SVmean=mean(SVmean,2,'omitnan');
            crossSpec(is).SUeddy=mean(SUeddy,2,'omitnan');
            crossSpec(is).SVeddy=mean(SVeddy,2,'omitnan');
        end

        % 7) Existing Moulton et al.-style velocity scale for comparison.
        Uscale0 = estimate_moulton_scale(info,x,meta);

        % Store one self-contained run record. This avoids dimension errors
        % when cases have different Nx, Ny or time records.
        R = struct();
        R.meta=meta; R.x=x; R.y=y; R.dep=dep; R.Nt=Nt;
        R.uRip=uRip; R.sigmaRip=sigmaRip; R.stdRip=sigmaRip;
        R.uRip_BP=uRip_BP; R.sigmaRip_BP=sigmaRip_BP;
        R.uRip_t_crest=uRip_t_crest; R.uRip_t_BP=uRip_t_BP;
        R.timeSec=timeSec; R.dtStats=dtStats;
        R.temporalSpec=struct('f',fRip,'P_uRip',P_uRip_t,'P_uRip_BP',P_uRip_BP_t);
        R.uRip_vs_y_crest=uRip_vs_y_crest; R.uRip_vs_y_BP=uRip_vs_y_BP;
        R.vFeeder_vs_x=vFeeder_vs_x; R.vFeeder_x_t=vFeeder_x_t;
        R.WripY_crest=WripY_crest; R.WripY_BP=WripY_BP; R.WfeederX=WfeederX;
        R.WripY_transport_crest=WripY_transport_crest;
        R.WripY_transport_BP=WripY_transport_BP;
        R.WfeederX_transport=WfeederX_transport;
        R.Hr_crest=Hr_crest; R.Hr_BP=Hr_BP; R.Hf=Hf;
        R.Qrip_crest=Qrip_crest; % offshore-directed positive-part transport
        R.Qrip_offshore_crest=Qrip_crest;
        R.Qrip_net_crest=Qrip_net_crest;
        R.Qrip_onshore_crest=Qrip_onshore_crest;
        R.Qrip_BP=Qrip_BP; R.Qfeeder=Qfeeder;
        R.qRipY_crest=qRipY_crest; R.qRipY_crest_channel=qRipCrest;
        R.qRipY_signed_crest=qRipY_signed_crest;
        R.qRipY_onshore_crest=qRipY_onshore_crest;
        R.yRip_channel=yRip; R.qRipY_BP=qRipY_BP; R.qFeederX=qFeederX;
        R.geometryWidthRatio=geometryWidthRatio;
        R.geometryWidthRatio_transport=geometryWidthRatio_transport; % Wfeeder/Wrip
        R.geometryDepthRatio=geometryDepthRatio;
        R.geometryDepthWidthRatio=geometryDepthWidthRatio;
        R.geometryTransportRatio=geometryTransportRatio;
        R.geometryAreaRatio_transport=geometryAreaRatio_transport; % (Hf Wf)/(Hr Wr)
        R.transportClosure=transportClosure;
        R.transportClosureNet=transportClosureNet;
        R.uFeeder_peak=uFeeder_peak;
        R.uFeeder_transport=uFeeder_transport;
        R.uRip_transport=uRip_transport;
        R.domainMKE=domainMKE; R.domainEKE=domainEKE; R.domainKE=domainKE;
        R.domainMKE_areaMean=domainMKE_areaMean; R.domainEKE_areaMean=domainEKE_areaMean;
        R.channelMKE=channelMKE; R.channelEKE=channelEKE;
        R.Uscale0=Uscale0;
        R.cRip_i=safe_ratio_local(uRip,Uscale0);
        R.cSigmaRip_i=safe_ratio_local(sigmaRip,Uscale0);
        R.cRipTransport_i=safe_ratio_local(uRip_transport,Uscale0);
        R.cFeederTransport_i=safe_ratio_local(uFeeder_transport,Uscale0);
        R.CVRip=safe_ratio_local(sigmaRip,uRip);
        R.alongSpec=alongSpec; R.crossSpec=crossSpec;
        R.xStations=xStations; R.stationNames=stationNames;
        R.yCenter=y0; R.channelMask=channelMask; R.yLowMask=yLowMask; R.yHighMask=yHighMask;
        R.Umean=UmeanWet; R.Vmean=VmeanWet;
        R.UeddyRMS=sqrt(mean(U.^2,3,'omitnan')); R.VeddyRMS=sqrt(mean(V.^2,3,'omitnan'));
        if runCount==0
            runCount=1;
            RUNS=R;
        else
            runCount=runCount+1; RUNS(runCount)=R; %#ok<SAGROW>
        end

        if cfg.makePlots
            make_case_figures(R,caseFigDir,cfg);
        end
    end

    if cfg.savePerCaseMat
        idxCase = arrayfun(@(r) strcmp(r.meta.CASE,CASE),RUNS);
        if any(idxCase)
            RUNS_CASE=RUNS(idxCase); %#ok<NASGU>
            save(fullfile(matDir,'WaveAverageVelocityStats.mat'),'RUNS_CASE','cfg','-v7.3');
        end
    end
end

if isempty(RUNS)
    error('No runs were processed. Check cfg.rootDIR, CASES and run metadata paths.');
end

% Combined archive expected by comparison script.
metaSummary = struct('created',datestr(now),'nRuns',numel(RUNS),'rootDIR',cfg.rootDIR); %#ok<NASGU>
save(fullfile(cfg.matDIR,cfg.outputMatName),'RUNS','cfg','metaSummary','-v7.3');
fprintf('\nProcessed %d runs. Case-level archive: %s\n',numel(RUNS),fullfile(cfg.matDIR,cfg.outputMatName));

%% =========================== LOCAL FUNCTIONS ==========================
function meta=decode_run_parameters(runName)
    meta=struct('gridName','','height',NaN,'period',NaN,'spread',NaN,'direction',NaN);
    tok=regexp(char(runName),'^(.*?)_h(\d+)t(\d+)s(\d+)d(\d+)','tokens','once');
    if isempty(tok)
        meta.gridName=char(runName); return
    end
    meta.gridName=tok{1};
    meta.height=str2double(tok{2})/10;
    meta.period=str2double(tok{3});
    meta.spread=str2double(tok{4});
    meta.direction=str2double(tok{5});
end

function [morphology,position,profileClass]=classify_rip_grid(gridName)
    g=lower(char(gridName));
    if startsWith(g,'bar1rip')
        morphology='bar'; position='onshore';
    elseif startsWith(g,'ter1rip')
        morphology='terrace'; position='onshore';
    elseif startsWith(g,'barrip')
        morphology='bar'; position='offshore';
    elseif startsWith(g,'terrip')
        morphology='terrace'; position='offshore';
    else
        morphology='unknown'; position='unknown';
    end
    profileClass=[morphology '_' position];
end

function r=safe_ratio_local(a,b)
    if ~isscalar(a) || ~isscalar(b) || ~isfinite(a) || ~isfinite(b) || abs(b)<eps
        r=NaN;
    else
        r=a/b;
    end
end

function value=getfield_default(s,name,defaultValue)
    if isstruct(s) && isfield(s,name) && ~isempty(s.(name))
        value=s.(name);
    else
        value=defaultValue;
    end
end

function idx=nearest_index(v,target)
    if ~isfinite(target), target=median(v,'omitnan'); end
    [~,idx]=min(abs(v-target));
end

function w=coordinate_widths(c)
    c=c(:); n=numel(c);
    if n<2, w=1; return; end
    dc=diff(c);
    edges=[c(1)-dc(1)/2; 0.5*(c(1:end-1)+c(2:end)); c(end)+dc(end)/2];
    w=diff(edges);
end

function [S,k]=spatial_psd_1d(coord,A,isPeriodic,periodLength,nSmooth)
% One-sided spatial PSD. Rows are samples along coordinate; columns are snapshots.
    coord=double(coord(:)); A=double(A);
    if isvector(A), A=A(:); end
    if size(A,1)~=numel(coord)
        if size(A,2)==numel(coord), A=A.'; else, error('Spectrum array does not match coordinate length.'); end
    end
    % Remove duplicated periodic endpoint, if coordinate range spans the full period.
    if isPeriodic && isfinite(periodLength) && numel(coord)>3
        ds0=median(diff(coord));
        if abs((coord(end)-coord(1))-periodLength) < 0.51*abs(ds0)
            coord(end)=[]; A(end,:)=[];
        end
    end
    % Resample nonuniform coordinates to a uniform coordinate before FFT.
    ds=median(diff(coord));
    if any(~isfinite(diff(coord))) || ds<=0, error('Invalid spectral coordinate.'); end
    if max(abs(diff(coord)-ds)) > 1e-3*abs(ds)
        cq=linspace(coord(1),coord(end),numel(coord)).';
        Aq=nan(numel(cq),size(A,2));
        for q=1:size(A,2)
            Aq(:,q)=interp1(coord,A(:,q),cq,'linear','extrap');
        end
        coord=cq; A=Aq; ds=median(diff(coord));
    end
    n=size(A,1);
    if isPeriodic, win=ones(n,1); else, win=hamming_symmetric(n); end
    A=fillmissing(A,'constant',0);
    Aw=A.*win;
    F=fft(Aw,[],1);
    nFreq=floor(n/2)+1;
    S=abs(F(1:nFreq,:)).^2 .* (ds/sum(win.^2));
    if mod(n,2)==0
        if nFreq>2, S(2:end-1,:)=2*S(2:end-1,:); end
    else
        if nFreq>1, S(2:end,:)=2*S(2:end,:); end
    end
    k=(0:nFreq-1)'/(n*ds);
    if nargin>=5 && nSmooth>1
        kernel=ones(nSmooth,1)/nSmooth;
        S=conv2(S,kernel,'same');
    end
end

function width=equivalent_transport_width(coord,q)
% Equivalent rectangular width: integral(q ds)/max(q), for nonnegative q.
    coord=coord(:); q=q(:);
    if numel(coord)~=numel(q) || numel(q)<2, width=NaN; return; end
    w=coordinate_widths(coord);
    good=isfinite(q)&isfinite(w)&w>0;
    if ~any(good), width=NaN; return; end
    q(~good)=0;
    qmax=max(q,[],'omitnan'); qint=sum(q.*w,'omitnan');
    if ~isfinite(qmax)||qmax<=0||~isfinite(qint)||qint<=0
        width=NaN;
    else
        width=qint/qmax;
    end
end

function hEff=safe_weighted_mean(hq,weights,q)
% Transport-weighted depth: hq=H*q, with q=H*directed velocity.
    hq=hq(:); q=q(:); weights=weights(:);
    good=isfinite(hq)&isfinite(q)&isfinite(weights)&weights>0&q>0;
    denom=sum(q(good).*weights(good));
    if denom<=0 || ~isfinite(denom), hEff=NaN;
    else, hEff=sum(hq(good).*weights(good))/denom; end
end

function [qMean,hqMean]=band_transport_profile(H,V,bandMask,direction,Nx,Nt)
% Alongshore-band-mean directed transport profile on cross-shore x.
% direction=+1 selects V>0; direction=-1 selects V<0.
    if ~any(bandMask), qMean=nan(Nx,1); hqMean=nan(Nx,1); return; end
    Hb=H(bandMask,:,:);
    Vdirected=max(direction*V(bandMask,:,:),0);
    qBand=Hb.*Vdirected;
    hqBand=Hb.^2.*Vdirected;
    qXT=reshape(mean(qBand,1,'omitnan'),Nx,Nt);
    hqXT=reshape(mean(hqBand,1,'omitnan'),Nx,Nt);
    qMean=mean(qXT,2,'omitnan');
    hqMean=mean(hqXT,2,'omitnan');
end

function width=fwhm_about_peak(coord,profile,center,positiveOnly,periodLength)
% Width between half-maximum crossings around the dominant peak.
    coord=coord(:); p=profile(:);
    if numel(coord)~=numel(p), width=NaN; return; end
    good=isfinite(coord)&isfinite(p);
    coord=coord(good); p=p(good);
    if numel(p)<3, width=NaN; return; end
    if isfinite(periodLength) && isfinite(center)
        coord=mod(coord-center+periodLength/2,periodLength)-periodLength/2;
        [coord,ord]=sort(coord); p=p(ord);
    end
    if positiveOnly, p=max(p,0); else, p=abs(p); end
    [pmax,ip]=max(p);
    if ~isfinite(pmax) || pmax<=0, width=NaN; return; end
    half=0.5*pmax;
    il=ip; ir=ip;
    while il>1 && p(il-1)>=half, il=il-1; end
    while ir<numel(p) && p(ir+1)>=half, ir=ir+1; end
    if il==1 || ir==numel(p), width=NaN; return; end
    xl=interp1([p(il-1) p(il)],[coord(il-1) coord(il)],half,'linear','extrap');
    xr=interp1([p(ir) p(ir+1)],[coord(ir) coord(ir+1)],half,'linear','extrap');
    width=abs(xr-xl);
end

function Uscale=estimate_moulton_scale(info,x,meta)
% Approximate Moulton et al. 2017 scaling.
    Uscale=NaN;
    if ~isfinite(meta.height)||~isfinite(meta.period)||meta.period<=0||~isfinite(meta.xc), return; end
    g=9.8; gammaBr=0.35;
    h0=meta.hWM;
    if ~isfinite(h0)||h0<=0, h0=9; fprintf('\nfixing wave-maker depth to h=9m in "estimate_moulton_scale"\n'), end
    omega=2*pi/meta.period;
    if exist('groupSpeed_FunwaveTVD','file')==2
        % Match the original compile script's FUNWAVE-TVD group-speed helper.
        cg=real(groupSpeed_FunwaveTVD(omega,h0));
    else
        % Linear-dispersion fallback if the FUNWAVE helper is not on the path.
        k0=fzero(@(k) g*k*tanh(k*h0)-omega^2,[1e-6 max(1,10/h0)]);
        cg=0.5*(g*tanh(k0*h0)+g*k0*h0*(sech(k0*h0))^2)/omega;
    end
    Hbr=nthroot(meta.height^4*cg^2*(gammaBr/g),5);
    ic=nearest_index(x,meta.xc);
    hcrest=0.03*(x(ic)-50)-meta.ac*exp(-0.5*((x(ic)-meta.xc)/max(meta.wc,eps))^2);
    deta=-gammaBr^2/16*(cosd(meta.direction)^2+0.5)*max(Hbr/gammaBr-hcrest,0);
    Uscale=sqrt(max(0,-2*g*deta));
end

function make_case_figures(R,outDir,cfg)
    runTag=regexprep(R.meta.RUN,'[^A-Za-z0-9_-]','_');
    titleTag=sprintf('%s | H=%.2f m, T=%.1f s, spread=%g deg',R.meta.RUN,R.meta.height,R.meta.period,R.meta.spread);
    % Figure 1: mean velocity and eddy RMS maps.
    f=figure('Visible',cfg.graphicsVisible,'Color','w','Position',[100 100 1100 700]);
    tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');
    nexttile; imagesc(R.x,R.y,R.Umean); axis xy tight; colorbar; title('Mean U'); xlabel('x (m)'); ylabel('y (m)');
    nexttile; imagesc(R.x,R.y,R.Vmean); axis xy tight; colorbar; title('Mean V'); xlabel('x (m)'); ylabel('y (m)');
    nexttile; imagesc(R.x,R.y,R.UeddyRMS); axis xy tight; colorbar; title('RMS eddy U'); xlabel('x (m)'); ylabel('y (m)');
    nexttile; imagesc(R.x,R.y,R.VeddyRMS); axis xy tight; colorbar; title('RMS eddy V'); xlabel('x (m)'); ylabel('y (m)');
    sgtitle(titleTag,'Interpreter','none'); exportgraphics(f,fullfile(outDir,[runTag '_velocity_maps.png']),'Resolution',220); close(f);

    % Figure 2: jet and feeder profiles plus summary numbers.
    f=figure('Visible',cfg.graphicsVisible,'Color','w','Position',[100 100 1350 800]);
    tiledlayout(f,2,3,'TileSpacing','compact','Padding','compact');
    nexttile; plot(R.y-R.yCenter,R.uRip_vs_y_crest,'k-','LineWidth',1.5); hold on;
    plot(R.y-R.yCenter,R.uRip_vs_y_BP,'r--','LineWidth',1.5); xline(0,':'); grid on;
    xlabel('y-y_0 (m)'); ylabel('U (m s^{-1})'); title('Time-mean rip jet'); legend('Bar crest','Breakpoint','Location','best');
    nexttile; plot(R.x,R.vFeeder_vs_x,'b-','LineWidth',1.5); grid on; xlabel('x (m)'); ylabel('V_{low}-V_{high} (m s^{-1})'); title('Feeder-current difference');
    nexttile; plot(R.yRip_channel-R.yCenter,R.qRipY_crest_channel,'k-','LineWidth',1.4); grid on;
    xlabel('y-y_0 (m)'); ylabel('H U^+ (m^2 s^{-1})'); title('Offshore rip transport profile');
    nexttile; plot(R.x,R.qFeederX,'b-','LineWidth',1.4); grid on;
    xlabel('x (m)'); ylabel('H |V_{in}| (m^2 s^{-1})'); title('Combined feeder transport profile');
    nexttile; bar([R.domainMKE R.domainEKE]); set(gca,'XTickLabel',{'Mean KE','Eddy KE'}); ylabel('Integrated KE per unit density (m^5 s^{-2})'); grid on;
    title('Domain-integrated kinetic energy');
    nexttile; axis off;
    txt=sprintf(['$u_{Rip}=%.3f~\\mathrm{m s^{-1}}$\n' ...
        '$\\sigma_{Rip}=%.3f~\\mathrm{m s^{-1}}$\n' ...
        '$u_{Rip,BP}=%.3f~\\mathrm{m s^{-1}}$\n' ...
        '$\\sigma_{Rip,BP}=%.3f~\\mathrm{m s^{-1}}$\n' ...
        'FWHM $W_{Rip,y}=%.1f~\\mathrm{m}$; $W_{Feeder,x}=%.1f~\\mathrm{m}$\n' ...
        'Transport $W_{Rip,y}=%.1f~\\mathrm{m}$; $W_{Feeder,x}=%.1f~\\mathrm{m}$\n' ...
        '$H_r=%.2f~\\mathrm{m}$; $H_f=%.2f~\\mathrm{m}$\n' ...
        '$W_f/W_r$ (FWHM)=%.3f\n' ...
        '$W_f/W_r$ (transport)=%.3f\n' ...
        '$(H_f W_{f,FWHM})/(H_r W_{r,FWHM})$=%.3f\n' ...
        '$Q_{r,off}=%.3f; Q_{r,net}=%.3f~[m^3/s]$\n' ...
        '$Q_f/Q_{r,off}=%.3f; Q_f/Q_{r,net}=%.3f$'], ...
        R.uRip,R.sigmaRip,R.uRip_BP,R.sigmaRip_BP, ...
        R.WripY_crest,R.WfeederX,R.WripY_transport_crest,R.WfeederX_transport, ...
        R.Hr_crest,R.Hf,R.geometryWidthRatio,R.geometryWidthRatio_transport,R.geometryDepthWidthRatio, ...
        R.Qrip_offshore_crest,R.Qrip_net_crest,R.transportClosure,R.transportClosureNet);
    text(0.05,0.95,txt,'Units','normalized','VerticalAlignment','top','FontSize',12,'interpreter','latex');
    sgtitle(titleTag,'Interpreter','none'); exportgraphics(f,fullfile(outDir,[runTag '_rip_feeder_KE.png']),'Resolution',220); close(f);

    % Figure 3: alongshore spectra, rows = locations, columns = U and V.
    f=figure('Visible',cfg.graphicsVisible,'Color','w','Position',[100 100 1150 850]);
    tiledlayout(f,3,2,'TileSpacing','compact','Padding','compact');
    for is=1:numel(R.alongSpec)
        S=R.alongSpec(is);
        nexttile; plot_spectrum_pair(S.ky,S.SUmean,S.SUeddy,'U',S.name);
        nexttile; plot_spectrum_pair(S.ky,S.SVmean,S.SVeddy,'V',S.name);
    end
    sgtitle([titleTag ' | alongshore spectra'],'Interpreter','none');
    exportgraphics(f,fullfile(outDir,[runTag '_alongshore_spectra.png']),'Resolution',220); close(f);

    % Figure 4: cross-shore spectra, rows = y transects, columns = U and V.
    f=figure('Visible',cfg.graphicsVisible,'Color','w','Position',[100 100 1150 850]);
    tiledlayout(f,3,2,'TileSpacing','compact','Padding','compact');
    for is=1:numel(R.crossSpec)
        S=R.crossSpec(is);
        nexttile; plot_spectrum_pair(S.kx,S.SUmean,S.SUeddy,'U',S.name);
        nexttile; plot_spectrum_pair(S.kx,S.SVmean,S.SVeddy,'V',S.name);
    end
    sgtitle([titleTag ' | cross-shore spectra'],'Interpreter','none');
    exportgraphics(f,fullfile(outDir,[runTag '_cross_shore_spectra.png']),'Resolution',220); close(f);

    % Figure 5: temporal spectrum of the instantaneous-in-time rip maximum
    % (the input fields are already wave-averaged snapshots).
    f=figure('Visible',cfg.graphicsVisible,'Color','w','Position',[100 100 900 500]);
    good=R.temporalSpec.f>0;
    loglog(R.temporalSpec.f(good),max(R.temporalSpec.P_uRip(good),eps),'k-','LineWidth',1.4); hold on;
    loglog(R.temporalSpec.f(good),max(R.temporalSpec.P_uRip_BP(good),eps),'r--','LineWidth',1.4);
    grid on; xlabel('Frequency (Hz)'); ylabel('S_{uRip} (m^2 s^{-2} Hz^{-1})');
    legend('Bar crest','Breakpoint','Location','best');
    title([titleTag ' | temporal spectrum of rip maximum'],'Interpreter','none');
    exportgraphics(f,fullfile(outDir,[runTag '_rip_pulsing_frequency_spectra.png']),'Resolution',220); close(f);
end

function [timeSec,dt] = get_output_time(ncFile,Nt,info,defaultDt)
    timeSec=[]; dt=defaultDt;
    try
        ni=ncinfo(ncFile);
        names={ni.Variables.Name};
        candidates={'time','Time','t','time_avg','time_average'};
        iv=find(ismember(names,candidates),1,'first');
        if ~isempty(iv)
            tv=double(ncread(ncFile,names{iv})); tv=tv(:);
            if numel(tv)==Nt
                units='';
                for ia=1:numel(ni.Variables(iv).Attributes)
                    if strcmpi(ni.Variables(iv).Attributes(ia).Name,'units')
                        units=lower(char(ni.Variables(iv).Attributes(ia).Value));
                    end
                end
                if contains(units,'day'), tv=tv*86400;
                elseif contains(units,'hour'), tv=tv*3600;
                elseif contains(units,'minute'), tv=tv*60;
                end
                timeSec=tv-tv(1);
                if Nt>1, dt=median(diff(timeSec),'omitnan'); end
            end
        end
    catch
        % Fall back to user-specified output interval.
    end
    if isempty(timeSec)
        possible={'dt_avg','dt_output','dt_stats','dt_save'};
        for ip=1:numel(possible)
            if isfield(info,possible{ip}) && isscalar(info.(possible{ip})) && info.(possible{ip})>0
                dt=double(info.(possible{ip})); break
            end
        end
        timeSec=(0:Nt-1)'*dt;
    end
    if ~isfinite(dt)||dt<=0, dt=defaultDt; timeSec=(0:Nt-1)'*dt; end
end

function w = hamming_symmetric(n)
    if n<=1
        w=ones(max(n,1),1);
    else
        w=0.54-0.46*cos(2*pi*(0:n-1)'/(n-1));
    end
end

function [P,f] = temporal_psd(q,dt)
    q=double(q(:)); n=numel(q); Fs=1/dt;
    q=q-mean(q,'omitnan'); q=fillmissing(q,'constant',0);
    w=hamming_symmetric(n); F=fft(q.*w);
    nf=floor(n/2)+1;
    P=abs(F(1:nf)).^2/(Fs*sum(w.^2));
    if mod(n,2)==0
        if nf>2, P(2:end-1)=2*P(2:end-1); end
    else
        if nf>1, P(2:end)=2*P(2:end); end
    end
    f=(0:nf-1)'*Fs/n;
end

function plot_spectrum_pair(k,Smean,Seddy,varName,locationName)
    k=k(:); Smean=Smean(:); Seddy=Seddy(:);
    good=k>0 & isfinite(k);
    loglog(k(good),max(Smean(good),eps),'-','LineWidth',1.3); hold on;
    loglog(k(good),max(Seddy(good),eps),'--','LineWidth',1.3);
    grid on; xlabel('Wavenumber (cycles m^{-1})'); ylabel(['S_' varName ' (m^3 s^{-2})']);
    title(sprintf('%s: %s',locationName,varName),'Interpreter','none');
    legend('Mean field','Eddy field','Location','best');
end
