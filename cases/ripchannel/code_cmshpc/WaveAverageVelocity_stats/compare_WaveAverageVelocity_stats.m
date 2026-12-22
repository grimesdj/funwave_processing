%% compare_WaveAverageVelocity_stats_pooled.m
% Case-level and pooled scaling analysis for FUNWAVE-TVD rip-channel runs.
%
% This script deliberately avoids exact geometryKey / uniqueGeometryKeys
% grouping. Each simulation remains one observation. Pooled through-origin
% least-squares coefficient estimates are formed by channel scale and broad profile class:
%   all, bar, terrace. Individual cases retain morphology and position
%   labels for descriptive case-level plots.
%
% The sigma_theta=1 deg subset supplies a low-spread reference coefficient
% for descriptive residual plots. A second pooled coefficient using all spreads
% is also reported. No exploratory regression models or trend fits are performed.

clearvars; close all; clc;

%% ------------------------- USER SETTINGS -----------------------------
rootDIR    = '/scratch/grimesdj/ripchannel/';
outDIR     = fullfile(rootDIR,'mat_data');
compFigDIR = fullfile(rootDIR,'comp_figures_pooled');
if ~exist(compFigDIR,'dir'), mkdir(compFigDIR); end
inputFile  = fullfile(outDIR,'BulkVelocityStats.mat');
referenceSpreadMax = 1; % sigma_theta <= this value is low-spread reference
makePlots = true;
graphicsVisible = 'on';

if ~isfile(inputFile)
    error('Cannot find compiled archive: %s. Run compile_WaveAverageVelocity_stats_pooled.m first.',inputFile);
end
D = load(inputFile,'RUNS','cfg');
RUNS = D.RUNS;
if isempty(RUNS), error('RUNS is empty in %s.',inputFile); end
nRun = numel(RUNS);

%% ------------------------- CASE-LEVEL TABLE --------------------------
CaseName   = strings(nRun,1); RunName  = strings(nRun,1); GridName = strings(nRun,1);
Morphology = strings(nRun,1); Position = strings(nRun,1); ProfileClass = strings(nRun,1);
Hs_m = nan(nRun,1); Tp_s = nan(nRun,1); Spread_deg = nan(nRun,1); Direction_deg = nan(nRun,1);
ChannelLength_m = nan(nRun,1); Xc_m = nan(nRun,1); ShorelineX_m = nan(nRun,1);
Convergence_x0  = nan(nRun,1); Convergence_shoreline = nan(nRun,1);
UscaleMoulton   = nan(nRun,1); uRip_mps             = nan(nRun,1); sigmaRip_mps = nan(nRun,1);
uRipBP_mps      = nan(nRun,1); sigmaRipBP_mps       = nan(nRun,1);
Qrip_m3s        = nan(nRun,1); QripOffshore_m3s     = nan(nRun,1); QripOnshore_m3s = nan(nRun,1);
Qfeeder_m3s     = nan(nRun,1); Qfeeder_over_Qrip    = nan(nRun,1); Qfeeder_over_QripOffshore = nan(nRun,1);
WripQ_m         = nan(nRun,1); WfeederQ_m           = nan(nRun,1);
Hrip_m          = nan(nRun,1); Hfeeder_m            = nan(nRun,1);
Wfeeder_over_Wrip = nan(nRun,1); AreaRatio_f_over_r = nan(nRun,1);
uFeederPeak_mps = nan(nRun,1); uFeederTransport_mps = nan(nRun,1); uRipTransport_mps = nan(nRun,1);
cRipTransport_i = nan(nRun,1); cFeederTransport_i   = nan(nRun,1);
DomainMKE       = nan(nRun,1); DomainEKE            = nan(nRun,1);

for i = 1:nRun
    r = RUNS(i); m = r.meta;
    % pre-allocate table 
    CaseName(i) = string(field_default(m,'CASE',''));
    RunName(i) = string(field_default(m,'RUN',''));
    GridName(i) = string(field_default(m,'gridName',''));
    [morph0,pos0,class0] = classify_rip_grid(char(GridName(i)));
    Morphology(i) = string(field_default(m,'morphology',morph0));
    Position(i) = string(field_default(m,'featurePosition',pos0));
    ProfileClass(i) = string(field_default(m,'profileClass',class0));
    Hs_m(i) = field_default(m,'height',NaN);
    Tp_s(i) = field_default(m,'period',NaN);
    Spread_deg(i) = field_default(m,'spread',NaN);
    Direction_deg(i) = field_default(m,'direction',NaN);
    ChannelLength_m(i) = field_default(m,'lc',NaN);
    Xc_m(i) = field_default(m,'xc',NaN);
    ShorelineX_m(i) = field_default(m,'x_shoreline_mean',NaN);
    Convergence_x0(i) = safe_ratio(Xc_m(i)-50,ChannelLength_m(i));
    Convergence_shoreline(i) = safe_ratio(Xc_m(i)-ShorelineX_m(i),ChannelLength_m(i));
    UscaleMoulton(i) = field_default(r,'Uscale0',NaN);
    uRip_mps(i) = field_default(r,'uRip',NaN);
    sigmaRip_mps(i) = field_default(r,'sigmaRip',NaN);
    uRipBP_mps(i) = field_default(r,'uRip_BP',NaN);
    sigmaRipBP_mps(i) = field_default(r,'sigmaRip_BP',NaN);
    Qrip_m3s(i) = field_default(r,'Qrip_net_crest',field_default(r,'Qrip_crest',NaN));
    QripOffshore_m3s(i) = field_default(r,'Qrip_offshore_crest',field_default(r,'Qrip_crest',NaN));
    QripOnshore_m3s(i) = field_default(r,'Qrip_onshore_crest',NaN);
    Qfeeder_m3s(i) = field_default(r,'Qfeeder',NaN);
    Qfeeder_over_Qrip(i) = field_default(r,'transportClosureNet',field_default(r,'transportClosure',NaN));
    Qfeeder_over_QripOffshore(i) = field_default(r,'transportClosure',NaN);
    WripQ_m(i) = field_default(r,'WripY_transport_crest',NaN);
    WfeederQ_m(i) = field_default(r,'WfeederX_transport',NaN);
    Hrip_m(i) = field_default(r,'Hr_crest',NaN);
    Hfeeder_m(i) = field_default(r,'Hf',NaN);
    Wfeeder_over_Wrip(i) = safe_ratio(WfeederQ_m(i),WripQ_m(i));
    AreaRatio_f_over_r(i) = safe_ratio(WfeederQ_m(i)*Hfeeder_m(i),WripQ_m(i)*Hrip_m(i));
    uFeederPeak_mps(i) = field_default(r,'uFeeder_peak',NaN);
    uFeederTransport_mps(i) = field_default(r,'uFeeder_transport',NaN);
    uRipTransport_mps(i) = field_default(r,'uRip_transport',NaN);
    cRipTransport_i(i) = field_default(r,'cRipTransport_i',NaN);
    cFeederTransport_i(i) = field_default(r,'cFeederTransport_i',NaN);
    DomainMKE(i) = field_default(r,'domainMKE',NaN);
    DomainEKE(i) = field_default(r,'domainEKE',NaN);
end

% create case-level coefficients
cRip_i = uRip_mps ./ UscaleMoulton;
cSigmaRip_i = sigmaRip_mps ./ UscaleMoulton;
CVRip = sigmaRip_mps ./ uRip_mps;

RunSummary = table(CaseName,RunName,GridName,Morphology,Position,ProfileClass, ...
    Hs_m,Tp_s,Spread_deg,Direction_deg,ChannelLength_m,Xc_m,ShorelineX_m, ...
    Convergence_x0,Convergence_shoreline,UscaleMoulton,uRip_mps,sigmaRip_mps, ...
    uRipBP_mps,sigmaRipBP_mps,cRip_i,cSigmaRip_i,CVRip, ...
    Qrip_m3s,QripOffshore_m3s,QripOnshore_m3s,Qfeeder_m3s,Qfeeder_over_Qrip, ...
    Qfeeder_over_QripOffshore,WripQ_m,WfeederQ_m,Hrip_m,Hfeeder_m, ...
    Wfeeder_over_Wrip,AreaRatio_f_over_r, ...
    uFeederPeak_mps,uFeederTransport_mps,uRipTransport_mps, ...
    cRipTransport_i,cFeederTransport_i,DomainMKE,DomainEKE);

%% -------------------- POOLED COEFFICIENT SUMMARIES -------------------
% The selected broad groups are all, bar, and terrace. Offshore/onshore
% position remains in RunSummary for descriptive stratification.
groupNames = ["all","bar","terrace"];
PoolSummary = build_pool_summary(RunSummary,groupNames,referenceSpreadMax);
lowRef = PoolSummary.Nref < 3 & PoolSummary.GroupClass ~= "all";
if any(lowRef)
    warning('Some morphology/channel-scale pools have fewer than three sigma_theta=1 reference cases. Inspect Nref in pooled_scaling_coefficients.csv.');
end

% Attach reference-pool normalized residuals to each case. This is the
% primary diagnostic for a directional-spread departure from the sigma=1
% reference relationship at the same lc and broad morphology.
cRip_ref_norm = nan(nRun,1); cSigma_ref_norm = nan(nRun,1);
for i = 1:nRun
    k = find(PoolSummary.GroupClass == Morphology(i) & ...
             abs(PoolSummary.ChannelLength_m-ChannelLength_m(i)) < 1e-8,1);
    if isempty(k)
        k = find(PoolSummary.GroupClass == "all" & ...
                 abs(PoolSummary.ChannelLength_m-ChannelLength_m(i)) < 1e-8,1);
    end
    if ~isempty(k) && isfinite(PoolSummary.cp_ref(k)) && PoolSummary.cp_ref(k)>0
        cRip_ref_norm(i) = uRip_mps(i)/(PoolSummary.cp_ref(k)*UscaleMoulton(i));
    end
    if ~isempty(k) && isfinite(PoolSummary.cSigma_ref(k)) && PoolSummary.cSigma_ref(k)>0
        cSigma_ref_norm(i) = sigmaRip_mps(i)/(PoolSummary.cSigma_ref(k)*UscaleMoulton(i));
    end
end
RunSummary.cRip_ref_normalized   = cRip_ref_norm;
RunSummary.cSigma_ref_normalized = cSigma_ref_norm;
% This width/depth normalization uses offshore-only transport because
% Hrip and Wrip are defined from the offshore-directed transport profile.
RunSummary.QripOffshore_over_Umoulton_Hr_Wr = ...
    QripOffshore_m3s ./ (UscaleMoulton .* Hrip_m .* WripQ_m);

%% --------------------------- EXPORT -----------------------------------
writetable(RunSummary,fullfile(compFigDIR,'run_case_level_summary.csv'));
writetable(PoolSummary,fullfile(compFigDIR,'pooled_scaling_coefficients.csv'));
save(fullfile(outDIR,'ComparisonStats_pooled.mat'),'RUNS','RunSummary', ...
    'PoolSummary','referenceSpreadMax','-v7.3');

%% ---------------------------- FIGURES --------------------------------
if makePlots
    poolGroups = groupNames;
    markers = {'o','s','d','^','v','>','<'};
    colors = lines(numel(poolGroups));
    morphologyClasses = ["bar","terrace"];
    morphologyMarkers = {'o','s'};
    morphologyColors = lines(numel(morphologyClasses));

    % 1. Pooled c_p against channel scale: reference and all-spread coefficients.
    f=figure('Visible',graphicsVisible,'Color','w','Position',[100 100 1100 500]);
    tiledlayout(f,1,2,'TileSpacing','compact','Padding','compact');
    for ip=1:2
        nexttile; hold on; grid on; box on;
        for j=1:numel(poolGroups)
            q=PoolSummary(PoolSummary.GroupClass==poolGroups(j),:);
            if ip==1
                good=isfinite(q.cp_ref)&q.cp_ref>0;
                yy=q.cp_ref(good); xx=q.ChannelLength_m(good);
                ttl='Reference-spread pooled coefficients (sigma_theta <= 1 deg)';
            else
                good=isfinite(q.cp_all)&q.cp_all>0;
                yy=q.cp_all(good); xx=q.ChannelLength_m(good);
                ttl='Pooled coefficients using all directional spreads';
            end
            plot(xx,yy,markers{j},'Color',colors(j,:), ...
                'MarkerFaceColor',colors(j,:),'MarkerSize',7,'DisplayName',poolGroups(j));
        end
        set(gca,'XScale','linear'); xlabel('Channel Gaussian scale l_c (m)');
        ylabel('Pooled c_{Rip}'); title(ttl); legend('Location','best');
    end
    exportgraphics(f,fullfile(compFigDIR,'pooled_cRip_vs_channel_length.png'),'Resolution',240); close(f);

    % 2. Pooled reference coefficient against geometric / transport ratios.
    f=figure('Visible',graphicsVisible,'Color','w','Position',[100 100 1250 480]);
    tiledlayout(f,1,3,'TileSpacing','compact','Padding','compact');
    for ip=1:3
        nexttile; hold on; grid on; box on;
        for j=1:numel(poolGroups)
            q=PoolSummary(PoolSummary.GroupClass==poolGroups(j),:);
            switch ip
                case 1, xx=q.meanWfeeder_over_Wrip; xl='W_{feeder,Q}/W_{rip,Q}';
                case 2, xx=q.meanAreaRatio_f_over_r; xl='(H_f W_{f,Q})/(H_r W_{r,Q})';
                case 3, xx=q.meanConvergence_shoreline; xl='(x_c-x_{shoreline})/l_c';
            end
            good=isfinite(xx)&isfinite(q.cp_ref)&q.cp_ref>0;
            plot(xx(good),q.cp_ref(good),markers{j},'Color',colors(j,:), ...
                'MarkerFaceColor',colors(j,:),'MarkerSize',7,'DisplayName',poolGroups(j));
        end
        xlabel(xl); ylabel('Reference pooled c_{Rip}');
        title('Transport / geometric diagnostic');
        if ip==1, legend('Location','best'); end
    end
    sgtitle('Pooled c_{Rip}: feeder-to-rip transport geometry and convergence');
    exportgraphics(f,fullfile(compFigDIR,'pooled_cRip_vs_transport_geometry.png'),'Resolution',240); close(f);

    % Transport-effective velocity coefficient versus the transport-area ratio.
    f=figure('Visible',graphicsVisible,'Color','w','Position',[100 100 850 550]); hold on; grid on; box on;
    for j=1:numel(poolGroups)
        q=PoolSummary(PoolSummary.GroupClass==poolGroups(j),:);
        good=isfinite(q.meanAreaRatio_f_over_r) & isfinite(q.cpTransport_ref) & q.cpTransport_ref>0;
        plot(q.meanAreaRatio_f_over_r(good),q.cpTransport_ref(good),markers{j}, ...
            'Color',colors(j,:),'MarkerFaceColor',colors(j,:),'MarkerSize',7, ...
            'DisplayName',poolGroups(j));
    end
    xlabel('(H_f W_{f,Q})/(H_r W_{r,Q})');
    ylabel('Pooled c_{Rip,transport}');
    title('Transport-effective rip speed versus feeder/rip transport area ratio');
    legend('Location','best');
    exportgraphics(f,fullfile(compFigDIR,'pooled_transport_speed_vs_area_ratio.png'),'Resolution',240); close(f);

    % 2b. Aggregate morphology comparison (offshore and onshore variants pooled).
    f=figure('Visible',graphicsVisible,'Color','w','Position',[100 100 850 550]); hold on; grid on; box on;
    morphNames=["bar","terrace"]; morphMarks={'o','s'};
    for j=1:numel(morphNames)
        q=PoolSummary(PoolSummary.GroupClass==morphNames(j) & ...
            isfinite(PoolSummary.cp_ref) & PoolSummary.cp_ref>0,:);
        plot(q.ChannelLength_m,q.cp_ref,morphMarks{j},'MarkerFaceColor','auto', ...
            'MarkerSize',8,'LineWidth',1.2,'DisplayName',morphNames(j));
    end
    xlabel('Channel Gaussian scale l_c (m)'); ylabel('Reference pooled c_{Rip}');
    title('Bar versus terrace: offshore and onshore variants pooled'); legend('Location','best');
    exportgraphics(f,fullfile(compFigDIR,'pooled_cRip_bar_vs_terrace.png'),'Resolution',240); close(f);

    % 3. Case-level normalized mean and pulsing response versus spread.
    f=figure('Visible',graphicsVisible,'Color','w','Position',[100 100 1100 500]);
    tiledlayout(f,1,2,'TileSpacing','compact','Padding','compact');
    nexttile; hold on; grid on; box on;
    for j=1:numel(morphologyClasses)
        q=RunSummary.Morphology==morphologyClasses(j) & isfinite(RunSummary.cRip_ref_normalized);
        plot(RunSummary.Spread_deg(q),RunSummary.cRip_ref_normalized(q),morphologyMarkers{j}, ...
            'Color',morphologyColors(j,:),'MarkerFaceColor',morphologyColors(j,:), ...
            'DisplayName',morphologyClasses(j));
    end
    yline(1,'k--'); xlabel('Directional spread (deg)');
    ylabel('u_{Rip}/(c_{p,ref} U_{Moulton})'); title('Mean rip response relative to reference');
    legend('Location','best');
    nexttile; hold on; grid on; box on;
    for j=1:numel(morphologyClasses)
        q=RunSummary.Morphology==morphologyClasses(j) & isfinite(RunSummary.cSigma_ref_normalized);
        plot(RunSummary.Spread_deg(q),RunSummary.cSigma_ref_normalized(q),morphologyMarkers{j}, ...
            'Color',morphologyColors(j,:),'MarkerFaceColor',morphologyColors(j,:), ...
            'DisplayName',morphologyClasses(j));
    end
    yline(1,'k--'); xlabel('Directional spread (deg)');
    ylabel('\sigma_{Rip}/(c_{\sigma,p,ref} U_{Moulton})'); title('Pulsing relative to reference');
    legend('Location','best');
    exportgraphics(f,fullfile(compFigDIR,'directional_spread_normalized_rip_response.png'),'Resolution',240); close(f);

    % 4. Transport response and section closure versus spread.
    f=figure('Visible',graphicsVisible,'Color','w','Position',[100 100 1100 500]);
    tiledlayout(f,1,2,'TileSpacing','compact','Padding','compact');
    nexttile; hold on; grid on; box on;
    for j=1:numel(morphologyClasses)
        q=RunSummary.Morphology==morphologyClasses(j) & isfinite(RunSummary.Qrip_m3s);
        plot(RunSummary.Spread_deg(q),RunSummary.Qrip_m3s(q),morphologyMarkers{j}, ...
            'Color',morphologyColors(j,:),'MarkerFaceColor',morphologyColors(j,:), ...
            'DisplayName',morphologyClasses(j));
    end
    xlabel('Directional spread (deg)'); ylabel('Q_{rip,net} (m^3 s^{-1})');
    title('Signed net rip transport'); legend('Location','best');
    nexttile; hold on; grid on; box on;
    for j=1:numel(morphologyClasses)
        q=RunSummary.Morphology==morphologyClasses(j) & isfinite(RunSummary.Qfeeder_over_Qrip);
        plot(RunSummary.Spread_deg(q),RunSummary.Qfeeder_over_Qrip(q),morphologyMarkers{j}, ...
            'Color',morphologyColors(j,:),'MarkerFaceColor',morphologyColors(j,:), ...
            'DisplayName',morphologyClasses(j));
    end
    yline(1,'k--'); xlabel('Directional spread (deg)'); ylabel('Q_{feeder}/Q_{rip}');
    title('Feeder / rip transport closure'); legend('Location','best');
    exportgraphics(f,fullfile(compFigDIR,'rip_transport_and_closure_vs_spread.png'),'Resolution',240); close(f);

    % 5. Individual cRip_i values versus lc, with symbol identifying profile.
    f=figure('Visible',graphicsVisible,'Color','w','Position',[100 100 850 550]); hold on; grid on; box on;
    for j=1:numel(morphologyClasses)
        q=RunSummary.Morphology==morphologyClasses(j) & isfinite(RunSummary.cRip_i);
        plot(RunSummary.ChannelLength_m(q),RunSummary.cRip_i(q),morphologyMarkers{j}, ...
            'Color',morphologyColors(j,:),'MarkerFaceColor',morphologyColors(j,:), ...
            'DisplayName',morphologyClasses(j));
    end
    xlabel('Channel Gaussian scale l_c (m)'); ylabel('Case coefficient c_{Rip,i}=u_{Rip}/U_{Moulton}');
    title('Case-level Moulton-normalized rip-current strength (individual cases)'); legend('Location','best');
    exportgraphics(f,fullfile(compFigDIR,'case_cRip_i_vs_channel_length.png'),'Resolution',240); close(f);

    % 6. Pooled alongshore spectra: cross-shore U at bar crest and alongshore
    % V in the inner trough (where the alongshore flow is strongest).
    make_pooled_alongshore_spectra(RUNS,RunSummary, ...
        fullfile(compFigDIR,'pooled_alongshore_spectra_barcrest_trough.png'),graphicsVisible);

    % 7. Domain-integrated MKE/EKE against U_Moulton^2. Point color denotes
    % directional spread, marker denotes morphology, and size denotes Hs.
    make_kinetic_energy_plot(RunSummary, ...
        fullfile(compFigDIR,'domain_MKE_EKE_vs_Moulton_and_spread.png'),graphicsVisible);
end

fprintf('\nPooled comparison products saved in %s\n',compFigDIR);
disp(PoolSummary);


%% ------------------------- LOCAL FUNCTIONS ---------------------------
function P = build_pool_summary(T,groupNames,spreadTol)
    lcVals=unique(T.ChannelLength_m(isfinite(T.ChannelLength_m)));
    rows=struct([]); nr=0;
    for ig=1:numel(groupNames)
        gn=groupNames(ig);
        gmask=group_mask(T,gn);
        for il=1:numel(lcVals)
            lc=lcVals(il);
            idx=find(gmask & abs(T.ChannelLength_m-lc)<1e-8);
            if isempty(idx), continue; end
            idxRef=idx(T.Spread_deg(idx)<=spreadTol);
            [cpAll,csAll]=pooled_coeff(T.UscaleMoulton(idx),T.uRip_mps(idx),T.sigmaRip_mps(idx));
            [cpRef,csRef]=pooled_coeff(T.UscaleMoulton(idxRef),T.uRip_mps(idxRef),T.sigmaRip_mps(idxRef));
            [cpTransportAll,~]=pooled_coeff(T.UscaleMoulton(idx),T.uRipTransport_mps(idx),nan(size(idx)));
            [cpTransportRef,~]=pooled_coeff(T.UscaleMoulton(idxRef),T.uRipTransport_mps(idxRef),nan(size(idxRef)));
            nr=nr+1;
            rows(nr).GroupClass=gn;
            rows(nr).ChannelLength_m=lc;
            rows(nr).N=numel(idx);
            rows(nr).Nref=numel(idxRef);
            rows(nr).cp_all=cpAll;
            rows(nr).cp_ref=cpRef;
            rows(nr).cpTransport_all=cpTransportAll;
            rows(nr).cpTransport_ref=cpTransportRef;
            rows(nr).cSigma_all=csAll;
            rows(nr).cSigma_ref=csRef;
            rows(nr).mean_cRip_i_ref=mean(T.cRip_i(idxRef),'omitnan');
            rows(nr).median_cRip_i_ref=median(T.cRip_i(idxRef),'omitnan');
            rows(nr).std_cRip_i_ref=std(T.cRip_i(idxRef),0,'omitnan');
            rows(nr).meanWfeeder_over_Wrip=mean(T.Wfeeder_over_Wrip(idxRef),'omitnan');
            rows(nr).meanAreaRatio_f_over_r=mean(T.AreaRatio_f_over_r(idxRef),'omitnan');
            rows(nr).meanConvergence_x0=mean(T.Convergence_x0(idxRef),'omitnan');
            rows(nr).meanConvergence_shoreline=mean(T.Convergence_shoreline(idxRef),'omitnan');
        end
    end
    if isempty(rows), P=table(); else, P=struct2table(rows); end
end

function [cp,cs] = pooled_coeff(U,u,sigma)
    good=isfinite(U)&U>0&isfinite(u);
    if any(good) && sum(U(good).^2)>eps
        cp=sum(U(good).*u(good))/sum(U(good).^2);
    else
        cp=NaN;
    end
    good=isfinite(U)&U>0&isfinite(sigma);
    if any(good) && sum(U(good).^2)>eps
        cs=sum(U(good).*sigma(good))/sum(U(good).^2);
    else
        cs=NaN;
    end
end

function mask=group_mask(T,groupName)
    if groupName=="all"
        mask=true(height(T),1);
    elseif groupName=="bar" || groupName=="terrace"
        mask=T.Morphology==groupName;
    else
        mask=T.ProfileClass==groupName;
    end
end

function make_kinetic_energy_plot(T,outFile,visible)
% Descriptive two-panel scatter only: no slopes, regressions, or fitted lines.
% Hs is represented by marker size; spread by color; morphology by marker.
    good = isfinite(T.UscaleMoulton) & T.UscaleMoulton>0 & ...
        isfinite(T.Spread_deg) & isfinite(T.Hs_m);
    spreads = unique(T.Spread_deg(good));
    if isempty(spreads)
        warning('No valid U_Moulton/spread values; skipping kinetic-energy plot.');
        return
    end
    cmap = lines(numel(spreads));
    hVals = T.Hs_m(good);
    hMin = min(hVals); hMax = max(hVals);
    if hMax>hMin
        markerSizes = 5 + 5*(T.Hs_m-hMin)/(hMax-hMin);
    else
        markerSizes = 7*ones(height(T),1);
    end
    morphs = ["bar","terrace"];
    morphMarkers = {'o','s'};
    f=figure('Visible',visible,'Color','w','Position',[100 100 1150 500]);
    tiledlayout(f,1,2,'TileSpacing','compact','Padding','compact');
    x=T.UscaleMoulton.^2;
    for ip=1:2
        nexttile; hold on; grid on; box on;
        if ip==1
            response=T.DomainMKE; ttl='Domain-integrated mean kinetic energy';
        else
            response=T.DomainEKE; ttl='Domain-integrated eddy kinetic energy';
        end
        for is=1:numel(spreads)
            for im=1:numel(morphs)
                q=good & T.Spread_deg==spreads(is) & T.Morphology==morphs(im) & ...
                    isfinite(response) & response>0;
                if any(q)
                    for ii=find(q(:)).'
                        plot(x(ii),response(ii),morphMarkers{im}, ...
                            'Color',cmap(is,:),'MarkerFaceColor',cmap(is,:), ...
                            'MarkerSize',markerSizes(ii),'HandleVisibility','off');
                    end
                end
            end
        end
        set(gca,'XScale','log','YScale','log');
        xlabel('U_{Moulton}^2 (m^2 s^{-2})');
        if ip==1, ylabel('MKE (m^5 s^{-2})'); else, ylabel('EKE (m^5 s^{-2})'); end
        title(ttl);
        hLeg=gobjects(numel(spreads)+numel(morphs),1);
        lab=cell(size(hLeg));
        for is=1:numel(spreads)
            hLeg(is)=plot(nan,nan,'o','Color',cmap(is,:),'MarkerFaceColor',cmap(is,:));
            lab{is}=sprintf('spread %.g deg',spreads(is));
        end
        for im=1:numel(morphs)
            hLeg(numel(spreads)+im)=plot(nan,nan,morphMarkers{im},'Color','k','MarkerFaceColor','k');
            lab{numel(spreads)+im}=char(morphs(im));
        end
        legend(hLeg,lab,'Location','bestoutside');
    end
    sgtitle('Integrated kinetic energy versus Moulton forcing scale (marker size increases with H_s)');
    exportgraphics(f,outFile,'Resolution',240); close(f);
end

function make_pooled_alongshore_spectra(RUNS,T,outFile,visible)
% Median spectra across cases at each directional spread. U is sampled at
% the bar crest; V is sampled in the inner trough. Solid/dashed denote mean
% rotational field / time-varying rotational departures.
    stationNames={'bar_crest','inner_trough'};
    fieldMean={'SUmean','SVmean'};
    fieldEddy={'SUeddy','SVeddy'};
    varNames={'S_{UU}','S_{VV}'};
    panelTitles={'Cross-shore velocity at bar crest','Alongshore velocity in inner trough'};
    iRef=[]; kyRef=[];
    for ir=1:numel(RUNS)
        if ~isfield(RUNS(ir),'alongSpec') || isempty(RUNS(ir).alongSpec), continue; end
        names={RUNS(ir).alongSpec.name};
        is=find(strcmp(names,'bar_crest'),1);
        if ~isempty(is)
            kyRef=RUNS(ir).alongSpec(is).ky(:);
            iRef=ir; break
        end
    end
    if isempty(iRef)
        warning('No alongSpec bar_crest spectra found. Re-run the compiler or check its archive.');
        return
    end
    kyRef=kyRef(isfinite(kyRef)&kyRef>0);
    if isempty(kyRef)
        warning('No positive alongshore wavenumbers found; skipping spectral plot.');
        return
    end
    spreads=unique(T.Spread_deg(isfinite(T.Spread_deg)));
    cmap=lines(numel(spreads));
    f=figure('Visible',visible,'Color','w','Position',[100 100 1200 520]);
    tiledlayout(f,1,2,'TileSpacing','compact','Padding','compact');
    for ip=1:2
        nexttile; hold on; grid on; box on;
        for is=1:numel(spreads)
            iMean=nan(numel(kyRef),0); iEddy=nan(numel(kyRef),0);
            for ir=1:numel(RUNS)
                if ir>height(T) || T.Spread_deg(ir)~=spreads(is), continue; end
                if ~isfield(RUNS(ir),'alongSpec') || isempty(RUNS(ir).alongSpec), continue; end
                names={RUNS(ir).alongSpec.name};
                ista=find(strcmp(names,stationNames{ip}),1);
                if isempty(ista), continue; end
                S=RUNS(ir).alongSpec(ista);
                if ~isfield(S,'ky') || ~isfield(S,fieldMean{ip}) || ~isfield(S,fieldEddy{ip}), continue; end
                k=S.ky(:);
                smRaw=S.(fieldMean{ip}); seRaw=S.(fieldEddy{ip});
                sm=smRaw(:); se=seRaw(:);
                good=isfinite(k)&k>0;
                k=k(good); sm=sm(good); se=se(good);
                if numel(k)<2, continue; end
                % Interpolate only over the spectrum's native wavenumber range.
                smi=interp1(k,sm,kyRef,'linear',NaN);
                sei=interp1(k,se,kyRef,'linear',NaN);
                iMean(:,end+1)=smi(:); %#ok<AGROW>
                iEddy(:,end+1)=sei(:); %#ok<AGROW>
            end
            if ~isempty(iMean)
                med=median(iMean,2,'omitnan');
                good=isfinite(med)&med>0;
                loglog(kyRef(good),med(good),'-','Color',cmap(is,:), ...
                    'LineWidth',1.5,'DisplayName',sprintf('%.g deg mean (n=%d)',spreads(is),size(iMean,2)));
            end
            if ~isempty(iEddy)
                med=median(iEddy,2,'omitnan');
                good=isfinite(med)&med>0;
                loglog(kyRef(good),med(good),'--','Color',cmap(is,:), ...
                    'LineWidth',1.5,'DisplayName',sprintf('%.g deg eddy (n=%d)',spreads(is),size(iEddy,2)));
            end
        end
        xlabel('Alongshore wavenumber k_y (cycles m^{-1})');
        ylabel(varNames{ip}); title(panelTitles{ip});
        legend('Location','bestoutside');
    end
    sgtitle('Median alongshore spectra pooled by directional spread (all profiles and H_s)');
    exportgraphics(f,outFile,'Resolution',240); close(f);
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

function v=field_default(s,name,defaultValue)
    if isstruct(s) && isfield(s,name) && ~isempty(s.(name))
        v=s.(name);
        if ischar(defaultValue) && isempty(v), v=defaultValue; end
    else
        v=defaultValue;
    end
end

function r=safe_ratio(a,b)
    if ~isscalar(a)||~isscalar(b)||~isfinite(a)||~isfinite(b)||abs(b)<eps
        r=NaN;
    else
        r=a/b;
    end
end
