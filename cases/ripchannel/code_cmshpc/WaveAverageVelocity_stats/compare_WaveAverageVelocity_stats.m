%% compare_WaveAverageVelocity_stats_RS.m
% Compare newly compiled rip, feeder, kinetic-energy and spatial-spectrum
% statistics. Zero-directional-spread runs determine geometry-specific
% velocity-scale coefficients, following the previous Moulton-style fit.

clearvars; close all; clc;

%% ------------------------- USER SETTINGS -----------------------------
rootDIR = '/scratch/grimesdj/ripchannel/';
outDIR = fullfile(rootDIR,'mat_data');
compFigDIR = fullfile(rootDIR,'comp_figures');
if ~exist(compFigDIR,'dir'), mkdir(compFigDIR); end

inputFile = fullfile(outDIR,'BulkVelocityStats.mat');
zeroSpreadTolerance = 1;  % degrees
makePlots = true;
graphicsVisible = 'on';

if ~isfile(inputFile)
    error('Cannot find compiled archive: %s. Run compile_WaveAverageVelocity_stats_RS.m first.',inputFile);
end
D=load(inputFile,'RUNS','cfg');
RUNS=D.RUNS;
if isempty(RUNS), error('RUNS is empty in %s.',inputFile); end

nRun=numel(RUNS);
spread=[RUNS.meta]; spread=[spread.spread];
height=[RUNS.meta]; height=[height.height];
channelLength=[RUNS.meta]; channelLength=[channelLength.lc];
geometryKeys=cell(nRun,1);
for ir=1:nRun, geometryKeys{ir}=RUNS(ir).meta.geometryKey; end
[uniqueGeometryKeys,~,groupID]=unique(geometryKeys,'stable');
nGroup=numel(uniqueGeometryKeys);

%% --------------------- FIT ZERO-SPREAD COEFFICIENTS ------------------
% Fit only the unmodified Moulton scaling:
%   uRip     = c_uRip     * U_Moulton
%   sigmaRip = c_sigmaRip * U_Moulton
% Geometric width/depth ratios are diagnostics plotted against c_uRip;
% they are NOT multiplied into U_Moulton and do not enter the cRip fit.
Coeff=struct([]);
for ig=1:nGroup
    idx=find(groupID==ig);
    idx0=idx(spread(idx)<=zeroSpreadTolerance);
    Usc=arrayfun(@(r)r.Uscale0,RUNS(idx0)).';
    u=arrayfun(@(r)r.uRip,RUNS(idx0)).';
    su=arrayfun(@(r)r.sigmaRip,RUNS(idx0)).';
    use=isfinite(Usc)&Usc>0&isfinite(u)&isfinite(su);
    cU=fit_through_origin(Usc(use),u(use));
    cS=fit_through_origin(Usc(use),su(use));

    Coeff(ig).geometryKey=uniqueGeometryKeys{ig};
    Coeff(ig).nRuns=numel(idx);
    Coeff(ig).nZeroSpread=numel(idx0);
    Coeff(ig).meanLc=mean(arrayfun(@(r)r.meta.lc,RUNS(idx0)),'omitnan');
    Coeff(ig).c_uRip=cU;
    Coeff(ig).c_sigmaRip=cS;
    Coeff(ig).meanWripY_FWHM=mean(arrayfun(@(r)r.WripY_crest,RUNS(idx0)),'omitnan');
    Coeff(ig).meanWfeederX_FWHM=mean(arrayfun(@(r)r.WfeederX,RUNS(idx0)),'omitnan');
    Coeff(ig).meanWidthRatio_FWHM=mean(arrayfun(@(r)r.geometryWidthRatio,RUNS(idx0)),'omitnan');
    Coeff(ig).meanWripY_transport=mean(arrayfun(@(r)r.WripY_transport_crest,RUNS(idx0)),'omitnan');
    Coeff(ig).meanWfeederX_transport=mean(arrayfun(@(r)r.WfeederX_transport,RUNS(idx0)),'omitnan');
    Coeff(ig).meanWidthRatio_transport=mean(arrayfun(@(r)r.geometryWidthRatio_transport,RUNS(idx0)),'omitnan');
    Coeff(ig).meanHf=mean(arrayfun(@(r)r.Hf,RUNS(idx0)),'omitnan');
    Coeff(ig).meanHr=mean(arrayfun(@(r)r.Hr_crest,RUNS(idx0)),'omitnan');
    Coeff(ig).meanDepthRatio=mean(arrayfun(@(r)r.geometryDepthRatio,RUNS(idx0)),'omitnan');
    Coeff(ig).meanTransportRatio=mean(arrayfun(@(r)r.geometryTransportRatio,RUNS(idx0)),'omitnan');
    Coeff(ig).meanDepthWidthRatio=mean(arrayfun(@(r)r.geometryDepthWidthRatio,RUNS(idx0)),'omitnan');

    % Attach only the raw Moulton-fit coefficients; geometry remains diagnostic.
    for jj=idx(:).'
        RUNS(jj).c_uRip=cU;
        RUNS(jj).c_sigmaRip=cS;
        RUNS(jj).uRip_normalized=safe_ratio(RUNS(jj).uRip,cU*RUNS(jj).Uscale0);
        RUNS(jj).sigmaRip_normalized=safe_ratio(RUNS(jj).sigmaRip,cS*RUNS(jj).Uscale0);
    end
end

% Coefficient and run-summary tables.
geomKeyCol=string({Coeff.geometryKey}).';
nRunsCol=[Coeff.nRuns].'; nZeroCol=[Coeff.nZeroSpread].'; meanLcCol=[Coeff.meanLc].';
cUCol=[Coeff.c_uRip].'; cSCol=[Coeff.c_sigmaRip].';
wripFCol=[Coeff.meanWripY_FWHM].'; wfeedFCol=[Coeff.meanWfeederX_FWHM].'; ratioFCol=[Coeff.meanWidthRatio_FWHM].';
wripQCol=[Coeff.meanWripY_transport].'; wfeedQCol=[Coeff.meanWfeederX_transport].'; ratioQCol=[Coeff.meanWidthRatio_transport].';
hfCol=[Coeff.meanHf].'; hrCol=[Coeff.meanHr].'; depthRatioCol=[Coeff.meanDepthRatio].'; transportRatioCol=[Coeff.meanTransportRatio].'; depthWidthRatioCol=[Coeff.meanDepthWidthRatio].';
CoeffTable=table(geomKeyCol,nRunsCol,nZeroCol,meanLcCol,cUCol,cSCol,wripFCol,wfeedFCol,ratioFCol, ...
    wripQCol,wfeedQCol,ratioQCol,hfCol,hrCol,depthRatioCol,transportRatioCol,depthWidthRatioCol, ...
    'VariableNames',{'Geometry','NRuns','NZeroSpread','MeanLc_m','c_uRip','c_sigmaRip', ...
    'MeanWripY_FWHM_m','MeanWfeederX_FWHM_m','MeanWidthRatio_FWHM', ...
    'MeanWripY_transport_m','MeanWfeederX_transport_m','MeanWidthRatio_transport', ...
    'MeanHf_m','MeanHr_m','MeanDepthRatio_Hf_Hr','MeanTransportWidthRatio','MeanDepthWidthRatio'});
caseCol=strings(nRun,1); runCol=strings(nRun,1); gridCol=strings(nRun,1);
for ir=1:nRun
    caseCol(ir)=string(RUNS(ir).meta.CASE); runCol(ir)=string(RUNS(ir).meta.RUN); gridCol(ir)=string(RUNS(ir).meta.gridName);
end
periodRun=arrayfun(@(r)r.meta.period,RUNS).';
RunSummary=table(caseCol,runCol,gridCol,height(:),periodRun,spread(:),channelLength(:), ...
    arrayfun(@(r)r.uRip,RUNS).',arrayfun(@(r)r.sigmaRip,RUNS).', ...
    arrayfun(@(r)r.uRip_BP,RUNS).',arrayfun(@(r)r.sigmaRip_BP,RUNS).', ...
    arrayfun(@(r)r.WripY_crest,RUNS).',arrayfun(@(r)r.WfeederX,RUNS).', ...
    arrayfun(@(r)r.WripY_transport_crest,RUNS).',arrayfun(@(r)r.WfeederX_transport,RUNS).', ...
    arrayfun(@(r)r.Hr_crest,RUNS).',arrayfun(@(r)r.Hf,RUNS).', ...
    arrayfun(@(r)r.geometryWidthRatio,RUNS).',arrayfun(@(r)r.geometryWidthRatio_transport,RUNS).', ...
    arrayfun(@(r)r.geometryDepthRatio,RUNS).',arrayfun(@(r)r.geometryTransportRatio,RUNS).', ...
    arrayfun(@(r)r.geometryDepthWidthRatio,RUNS).', ...
    arrayfun(@(r)r.Qrip_crest,RUNS).',arrayfun(@(r)r.Qfeeder,RUNS).', ...
    arrayfun(@(r)r.transportClosure,RUNS).',arrayfun(@(r)r.domainMKE,RUNS).',arrayfun(@(r)r.domainEKE,RUNS).',arrayfun(@(r)r.Uscale0,RUNS).', ...
    'VariableNames',{'Case','Run','Grid','Hs_m','Tp_s','Spread_deg','ChannelLength_m', ...
    'uRip_mps','sigmaRip_mps','uRipBP_mps','sigmaRipBP_mps', ...
    'WripY_FWHM_m','WfeederX_FWHM_m','WripY_transport_m','WfeederX_transport_m', ...
    'Hr_crest_m','Hf_m','WidthRatio_FWHM','WidthRatio_transport','DepthRatio_Hf_Hr','TransportWidthRatio','DepthWidthRatio', ...
    'Qrip_crest_m3s','Qfeeder_m3s','Qfeeder_over_Qrip','DomainMKE','DomainEKE','UscaleMoulton'});
writetable(CoeffTable,fullfile(compFigDIR,'velocity_scaling_coefficients.csv'));
writetable(RunSummary,fullfile(compFigDIR,'run_velocity_energy_summary.csv'));
save(fullfile(outDIR,'ComparisonStats_RS.mat'),'RUNS','Coeff','CoeffTable','RunSummary','zeroSpreadTolerance','-v7.3');

%% --------------------------- PLOTTING ---------------------------------
if makePlots
    uniqueSpreads=unique(spread(isfinite(spread)));
    nSpread=max(1,numel(uniqueSpreads));
    colorMap=turbo(nSpread);
    markers={'o','s','d','^','v','>','<','p','h','x','+'};
    hmin=min(height,[],'omitnan'); hspan=max(height,[],'omitnan')-hmin;
    markerSize=4+3*(height-hmin)/max(eps,hspan);

    % 1. Rip-current velocity versus Moulton scale with zero-spread fit.
    f=figure('Visible',graphicsVisible,'Color','w','Position',[100 100 900 650]); hold on; grid on; box on;
    for ir=1:nRun
        ig=groupID(ir); is=nearest_value_index(uniqueSpreads,spread(ir));
        mk=markers{1+mod(ig-1,numel(markers))};
        xx=RUNS(ir).c_uRip*RUNS(ir).Uscale0;
        plot(xx,RUNS(ir).uRip,mk,'Color',colorMap(is,:),'MarkerSize',markerSize(ir),'LineWidth',1.2);
    end
    lim=finite_max([arrayfun(@(r)r.uRip,RUNS),arrayfun(@(r)r.Uscale0*r.c_uRip,RUNS)]);
    if isfinite(lim)&&lim>0, plot([0 lim],[0 lim],'k--'); xlim([0 lim*1.05]); ylim([0 lim*1.05]); end
    xlabel('c_{uRip} U_{Moulton} (m s^{-1})'); ylabel('u_{Rip} (m s^{-1})');
    title('Mean maximum rip-channel velocity; coefficients fitted to zero-spread cases');
    add_spread_legend(uniqueSpreads,colorMap); exportgraphics(f,fullfile(compFigDIR,'uRip_vs_Moulton_scale.png'),'Resolution',250); close(f);

    % 2. Pulsing amplitude against Moulton scale.
    f=figure('Visible',graphicsVisible,'Color','w','Position',[100 100 900 650]); hold on; grid on; box on;
    for ir=1:nRun
        ig=groupID(ir); is=nearest_value_index(uniqueSpreads,spread(ir));
        mk=markers{1+mod(ig-1,numel(markers))};
        xx=RUNS(ir).c_sigmaRip*RUNS(ir).Uscale0;
        plot(xx,RUNS(ir).sigmaRip,mk,'Color',colorMap(is,:),'MarkerSize',markerSize(ir),'LineWidth',1.2);
    end
    lim=finite_max([arrayfun(@(r)r.sigmaRip,RUNS),arrayfun(@(r)r.Uscale0*r.c_sigmaRip,RUNS)]);
    if isfinite(lim)&&lim>0, plot([0 lim],[0 lim],'k--'); xlim([0 lim*1.05]); ylim([0 lim*1.05]); end
    xlabel('c_{\sigma Rip} U_{Moulton} (m s^{-1})'); ylabel('\sigma_{Rip} (m s^{-1})');
    title('Temporal variability of maximum rip velocity');
    add_spread_legend(uniqueSpreads,colorMap); exportgraphics(f,fullfile(compFigDIR,'sigmaRip_vs_Moulton_scale.png'),'Resolution',250); close(f);

    % 3. Normalized mean and pulsing response versus directional spread.
    f=figure('Visible',graphicsVisible,'Color','w','Position',[100 100 1100 500]);
    tiledlayout(f,1,2,'TileSpacing','compact','Padding','compact');
    nexttile; hold on; grid on; box on;
    for ir=1:nRun
        ig=groupID(ir); is=nearest_value_index(uniqueSpreads,spread(ir));
        plot(spread(ir),RUNS(ir).uRip_normalized,markers{1+mod(ig-1,numel(markers))}, ...
            'Color',colorMap(is,:),'MarkerSize',markerSize(ir),'LineWidth',1.1);
    end
    yline(1,'k--'); xlabel('Directional spread (deg)'); ylabel('u_{Rip}/(c_{uRip} U_M)'); title('Mean rip velocity');
    nexttile; hold on; grid on; box on;
    for ir=1:nRun
        ig=groupID(ir); is=nearest_value_index(uniqueSpreads,spread(ir));
        plot(spread(ir),RUNS(ir).sigmaRip_normalized,markers{1+mod(ig-1,numel(markers))}, ...
            'Color',colorMap(is,:),'MarkerSize',markerSize(ir),'LineWidth',1.1);
    end
    yline(1,'k--'); xlabel('Directional spread (deg)'); ylabel('\sigma_{Rip}/(c_{\sigma Rip} U_M)'); title('Rip pulsing');
    sgtitle('Directional-spread dependence (normalization fitted at zero spread)');
    exportgraphics(f,fullfile(compFigDIR,'rip_velocity_and_pulsing_vs_spread.png'),'Resolution',250); close(f);

    % 4. Geometric diagnostics versus channel geometry and raw cRip.
    % No geometric factor is applied to U_Moulton or to the fitted cRip.
    f=figure('Visible',graphicsVisible,'Color','w','Position',[100 100 1150 850]);
    tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');
    nexttile; hold on; grid on; box on;
    for ig=1:nGroup
        plot(Coeff(ig).meanWidthRatio_FWHM,Coeff(ig).c_uRip,'o', ...
            'MarkerSize',7,'LineWidth',1.2,'DisplayName',sprintf('l_c=%.0f m',Coeff(ig).meanLc));
    end
    xlabel('Mean FWHM width ratio W_{f,x}/W_{r,y}'); ylabel('Raw c_{Rip}');
    title('c_{Rip} versus FWHM geometric ratio'); legend('Location','bestoutside');

    nexttile; hold on; grid on; box on;
    for ig=1:nGroup
        plot(Coeff(ig).meanWidthRatio_transport,Coeff(ig).c_uRip,'s', ...
            'MarkerSize',7,'LineWidth',1.2,'DisplayName',sprintf('l_c=%.0f m',Coeff(ig).meanLc));
    end
    xlabel('Mean transport-width ratio W_{f,Q}/W_{r,Q}'); ylabel('Raw c_{Rip}');
    title('c_{Rip} versus transport-width ratio'); legend('Location','bestoutside');

    nexttile; hold on; grid on; box on;
    for ir=1:nRun
        is=nearest_value_index(uniqueSpreads,spread(ir));
        plot(channelLength(ir),RUNS(ir).geometryWidthRatio_transport,'o', ...
            'Color',colorMap(is,:),'MarkerSize',markerSize(ir),'LineWidth',1.1);
    end
    xlabel('Gaussian channel scale l_c (m)'); ylabel('W_{f,Q}/W_{r,Q}');
    title('Transport-equivalent width ratio');

    nexttile; hold on; grid on; box on;
    for ig=1:nGroup
        plot(Coeff(ig).meanDepthWidthRatio,Coeff(ig).c_uRip,'d', ...
            'MarkerSize',7,'LineWidth',1.2,'DisplayName',sprintf('l_c=%.0f m',Coeff(ig).meanLc));
    end
    xlabel('(H_f W_{f,FWHM})/(H_r W_{r,FWHM})'); ylabel('Raw c_{Rip}');
    title('c_{Rip} versus depth-width area ratio'); legend('Location','bestoutside');
    sgtitle('Geometric diagnostics; c_{Rip} fitted without geometric correction');
    exportgraphics(f,fullfile(compFigDIR,'cRip_geometric_diagnostics.png'),'Resolution',250); close(f);

    % Continuity check: compare feeder inflow and rip-channel offshore transport.
    f=figure('Visible',graphicsVisible,'Color','w','Position',[100 100 850 550]); hold on; grid on; box on;
    for ir=1:nRun
        is=nearest_value_index(uniqueSpreads,spread(ir));
        plot(channelLength(ir),RUNS(ir).transportClosure,'o', ...
            'Color',colorMap(is,:),'MarkerSize',markerSize(ir),'LineWidth',1.1);
    end
    yline(1,'k--','Q_{feeder}=Q_{rip}');
    xlabel('Channel Gaussian scale l_c (m)'); ylabel('Q_{feeder}/Q_{rip}');
    title('Transport closure using the existing feeder and channel sections');
    exportgraphics(f,fullfile(compFigDIR,'feeder_rip_transport_closure.png'),'Resolution',250); close(f);

    % 4b. Direct comparison of FWHM and transport-equivalent widths.
    f=figure('Visible',graphicsVisible,'Color','w','Position',[100 100 1050 500]);
    tiledlayout(f,1,2,'TileSpacing','compact','Padding','compact');
    nexttile; hold on; grid on; box on;
    for ir=1:nRun
        is=nearest_value_index(uniqueSpreads,spread(ir));
        plot(RUNS(ir).WripY_crest,RUNS(ir).WripY_transport_crest,'o', ...
            'Color',colorMap(is,:),'MarkerSize',markerSize(ir),'LineWidth',1.1);
    end
    lim=finite_max([arrayfun(@(r)r.WripY_crest,RUNS),arrayfun(@(r)r.WripY_transport_crest,RUNS)]);
    if isfinite(lim)&&lim>0, plot([0 lim],[0 lim],'k--'); end
    xlabel('Rip-jet FWHM (m)'); ylabel('Rip transport-equivalent width (m)');
    title('Rip-current width definitions');
    nexttile; hold on; grid on; box on;
    for ir=1:nRun
        is=nearest_value_index(uniqueSpreads,spread(ir));
        plot(RUNS(ir).WfeederX,RUNS(ir).WfeederX_transport,'s', ...
            'Color',colorMap(is,:),'MarkerSize',markerSize(ir),'LineWidth',1.1);
    end
    lim=finite_max([arrayfun(@(r)r.WfeederX,RUNS),arrayfun(@(r)r.WfeederX_transport,RUNS)]);
    if isfinite(lim)&&lim>0, plot([0 lim],[0 lim],'k--'); end
    xlabel('Feeder-profile FWHM (m)'); ylabel('Feeder transport-equivalent width (m)');
    title('Feeder-current width definitions');
    sgtitle('FWHM versus transport-equivalent width (color indicates directional spread)');
    exportgraphics(f,fullfile(compFigDIR,'FWHM_vs_transport_widths.png'),'Resolution',250); close(f);

    % 4c. Domain-integrated mean/eddy kinetic energy versus wave conditions.
    f=figure('Visible',graphicsVisible,'Color','w','Position',[100 100 1100 750]);
    tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');
    nexttile; hold on; grid on; box on;
    for ir=1:nRun
        ig=groupID(ir); is=nearest_value_index(uniqueSpreads,spread(ir));
        plot(spread(ir),RUNS(ir).domainMKE,markers{1+mod(ig-1,numel(markers))},'Color',colorMap(is,:), ...
            'MarkerSize',markerSize(ir),'LineWidth',1.1);
    end
    xlabel('Directional spread (deg)'); ylabel('Integrated MKE (m^5 s^{-2})'); title('Mean kinetic energy vs spread');
    nexttile; hold on; grid on; box on;
    for ir=1:nRun
        ig=groupID(ir); is=nearest_value_index(uniqueSpreads,spread(ir));
        plot(spread(ir),RUNS(ir).domainEKE,markers{1+mod(ig-1,numel(markers))},'Color',colorMap(is,:), ...
            'MarkerSize',markerSize(ir),'LineWidth',1.1);
    end
    xlabel('Directional spread (deg)'); ylabel('Integrated EKE (m^5 s^{-2})'); title('Eddy kinetic energy vs spread');
    nexttile; hold on; grid on; box on;
    for ir=1:nRun
        ig=groupID(ir); is=nearest_value_index(uniqueSpreads,spread(ir));
        plot(height(ir),RUNS(ir).domainMKE,markers{1+mod(ig-1,numel(markers))},'Color',colorMap(is,:), ...
            'MarkerSize',markerSize(ir),'LineWidth',1.1);
    end
    xlabel('Incident wave height H_s (m)'); ylabel('Integrated MKE (m^5 s^{-2})'); title('Mean kinetic energy vs H_s');
    nexttile; hold on; grid on; box on;
    for ir=1:nRun
        ig=groupID(ir); is=nearest_value_index(uniqueSpreads,spread(ir));
        plot(height(ir),RUNS(ir).domainEKE,markers{1+mod(ig-1,numel(markers))},'Color',colorMap(is,:), ...
            'MarkerSize',markerSize(ir),'LineWidth',1.1);
    end
    xlabel('Incident wave height H_s (m)'); ylabel('Integrated EKE (m^5 s^{-2})'); title('Eddy kinetic energy vs H_s');
    sgtitle('Domain-integrated depth-weighted kinetic energy');
    exportgraphics(f,fullfile(compFigDIR,'domain_MKE_EKE_vs_wave_conditions.png'),'Resolution',250); close(f);

    % 5. Measured widths and transport-weighted effective depths.
    f=figure('Visible',graphicsVisible,'Color','w','Position',[100 100 1100 800]);
    tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');
    nexttile; hold on; grid on; box on;
    for ir=1:nRun
        is=nearest_value_index(uniqueSpreads,spread(ir));
        plot(channelLength(ir),RUNS(ir).WripY_crest,'o','Color',colorMap(is,:), ...
            'MarkerSize',markerSize(ir),'LineWidth',1.1);
    end
    xlabel('Channel Gaussian scale l_c (m)'); ylabel('Rip-jet FWHM W_{r,y} (m)'); title('Rip width: FWHM');

    nexttile; hold on; grid on; box on;
    for ir=1:nRun
        is=nearest_value_index(uniqueSpreads,spread(ir));
        plot(channelLength(ir),RUNS(ir).WripY_transport_crest,'s','Color',colorMap(is,:), ...
            'MarkerSize',markerSize(ir),'LineWidth',1.1);
    end
    xlabel('Channel Gaussian scale l_c (m)'); ylabel('Rip transport width W_{r,Q} (m)'); title('Rip width: transport equivalent');

    nexttile; hold on; grid on; box on;
    for ir=1:nRun
        is=nearest_value_index(uniqueSpreads,spread(ir));
        plot(channelLength(ir),RUNS(ir).Hf,'^','Color',colorMap(is,:), ...
            'MarkerSize',markerSize(ir),'LineWidth',1.1);
        plot(channelLength(ir),RUNS(ir).Hr_crest,'v','Color',colorMap(is,:), ...
            'MarkerSize',markerSize(ir),'LineWidth',1.1);
    end
    xlabel('Channel Gaussian scale l_c (m)'); ylabel('Transport-weighted depth (m)');
    title('Effective depths'); legend('H_f','H_r','Location','best');

    nexttile; hold on; grid on; box on;
    for ir=1:nRun
        is=nearest_value_index(uniqueSpreads,spread(ir));
        plot(channelLength(ir),RUNS(ir).geometryDepthWidthRatio,'d','Color',colorMap(is,:), ...
            'MarkerSize',markerSize(ir),'LineWidth',1.1);
    end
    xlabel('Channel Gaussian scale l_c (m)'); ylabel('(H_f W_{f,FWHM})/(H_r W_{r,FWHM})');
    title('Depth-width area ratio');
    sgtitle('Measured current widths and effective depths');
    exportgraphics(f,fullfile(compFigDIR,'rip_feeder_widths_depths.png'),'Resolution',250); close(f);

    % 6. Profiles and all alongshore/cross-shore spectra, grouped by geometry.
    for ig=1:nGroup
        idx=find(groupID==ig);
        key=uniqueGeometryKeys{ig}; safeKey=regexprep(key,'[^A-Za-z0-9_-]','_');
        % Current profiles for each run in the geometry group.
        f=figure('Visible',graphicsVisible,'Color','w','Position',[100 100 1100 650]);
        tiledlayout(f,1,2,'TileSpacing','compact','Padding','compact');
        nexttile; hold on; grid on; box on;
        for ir=idx(:).'
            is=nearest_value_index(uniqueSpreads,spread(ir));
            plot(RUNS(ir).y-RUNS(ir).yCenter,RUNS(ir).uRip_vs_y_crest,'Color',colorMap(is,:), ...
                'LineWidth',1.1,'DisplayName',run_label(RUNS(ir)));
        end
        xlabel('y-y_0 (m)'); ylabel('U (m s^{-1})'); title('Time-mean rip jet at bar crest');
        nexttile; hold on; grid on; box on;
        for ir=idx(:).'
            is=nearest_value_index(uniqueSpreads,spread(ir));
            plot(RUNS(ir).x,RUNS(ir).vFeeder_vs_x,'Color',colorMap(is,:), ...
                'LineWidth',1.1,'DisplayName',run_label(RUNS(ir)));
        end
        xlabel('x (m)'); ylabel('V_{low}-V_{high} (m s^{-1})'); title('Time-mean feeder-current difference');
        sgtitle(['Current profiles: ' key],'Interpreter','none');
        lg=legend('Location','bestoutside'); lg.Interpreter='none';
        exportgraphics(f,fullfile(compFigDIR,['profiles_' safeKey '.png']),'Resolution',220); close(f);

        % Alongshore spectra: all runs in this geometry, all stations, U and V.
        f=figure('Visible',graphicsVisible,'Color','w','Position',[100 100 1250 900]);
        tiledlayout(f,3,2,'TileSpacing','compact','Padding','compact');
        for is=1:3
            nexttile; hold on; grid on; box on;
            for ir=idx(:).'
                sp=RUNS(ir).alongSpec(is); cc=colorMap(nearest_value_index(uniqueSpreads,spread(ir)),:);
                good=sp.ky>0;
                loglog(sp.ky(good),max(sp.SUmean(good),eps),'-','Color',cc,'LineWidth',0.8+0.7*(height(ir)-hmin)/max(eps,hspan));
                loglog(sp.ky(good),max(sp.SUeddy(good),eps),'--','Color',cc,'LineWidth',0.8+0.7*(height(ir)-hmin)/max(eps,hspan));
            end
            xlabel('k_y (cycles m^{-1})'); ylabel('S_{UU} (m^3 s^{-2})'); title([RUNS(idx(1)).alongSpec(is).name ' : U']);
            nexttile; hold on; grid on; box on;
            for ir=idx(:).'
                sp=RUNS(ir).alongSpec(is); cc=colorMap(nearest_value_index(uniqueSpreads,spread(ir)),:);
                good=sp.ky>0;
                loglog(sp.ky(good),max(sp.SVmean(good),eps),'-','Color',cc,'LineWidth',0.8+0.7*(height(ir)-hmin)/max(eps,hspan));
                loglog(sp.ky(good),max(sp.SVeddy(good),eps),'--','Color',cc,'LineWidth',0.8+0.7*(height(ir)-hmin)/max(eps,hspan));
            end
            xlabel('k_y (cycles m^{-1})'); ylabel('S_{VV} (m^3 s^{-2})'); title([RUNS(idx(1)).alongSpec(is).name ' : V']);
        end
        sgtitle(['Alongshore spectra (color=spread, linewidth=H_s, solid=mean, dashed=eddy): ' key],'Interpreter','none');
        add_spread_legend(uniqueSpreads,colorMap);
        exportgraphics(f,fullfile(compFigDIR,['alongshore_spectra_' safeKey '.png']),'Resolution',220); close(f);

        % Temporal spectra of rip maximum: retain the original workflow's
        % pulsing-frequency diagnostic, now for both crest and breakpoint.
        f=figure('Visible',graphicsVisible,'Color','w','Position',[100 100 1050 500]);
        tiledlayout(f,1,2,'TileSpacing','compact','Padding','compact');
        nexttile; hold on; grid on; box on;
        for ir=idx(:).'
            cc=colorMap(nearest_value_index(uniqueSpreads,spread(ir)),:);
            q=RUNS(ir).temporalSpec; good=q.f>0;
            loglog(q.f(good),max(q.P_uRip(good),eps),'-','Color',cc, ...
                'LineWidth',0.8+0.7*(height(ir)-hmin)/max(eps,hspan));
        end
        xlabel('Frequency (Hz)'); ylabel('S_{uRip} (m^2 s^{-2} Hz^{-1})'); title('Bar-crest rip maximum');
        nexttile; hold on; grid on; box on;
        for ir=idx(:).'
            cc=colorMap(nearest_value_index(uniqueSpreads,spread(ir)),:);
            q=RUNS(ir).temporalSpec; good=q.f>0;
            loglog(q.f(good),max(q.P_uRip_BP(good),eps),'-','Color',cc, ...
                'LineWidth',0.8+0.7*(height(ir)-hmin)/max(eps,hspan));
        end
        xlabel('Frequency (Hz)'); ylabel('S_{uRip,BP} (m^2 s^{-2} Hz^{-1})'); title('Breakpoint rip maximum');
        sgtitle(['Rip pulsing spectra (color=spread, linewidth=H_s): ' key],'Interpreter','none');
        exportgraphics(f,fullfile(compFigDIR,['rip_pulsing_spectra_' safeKey '.png']),'Resolution',220); close(f);

        % Cross-shore spectra: all runs in this geometry, y locations, U and V.
        f=figure('Visible',graphicsVisible,'Color','w','Position',[100 100 1250 900]);
        tiledlayout(f,3,2,'TileSpacing','compact','Padding','compact');
        for is=1:3
            nexttile; hold on; grid on; box on;
            for ir=idx(:).'
                sp=RUNS(ir).crossSpec(is); cc=colorMap(nearest_value_index(uniqueSpreads,spread(ir)),:);
                good=sp.kx>0;
                loglog(sp.kx(good),max(sp.SUmean(good),eps),'-','Color',cc,'LineWidth',0.8+0.7*(height(ir)-hmin)/max(eps,hspan));
                loglog(sp.kx(good),max(sp.SUeddy(good),eps),'--','Color',cc,'LineWidth',0.8+0.7*(height(ir)-hmin)/max(eps,hspan));
            end
            xlabel('k_x (cycles m^{-1})'); ylabel('S_{UU} (m^3 s^{-2})'); title([RUNS(idx(1)).crossSpec(is).name ' : U']);
            nexttile; hold on; grid on; box on;
            for ir=idx(:).'
                sp=RUNS(ir).crossSpec(is); cc=colorMap(nearest_value_index(uniqueSpreads,spread(ir)),:);
                good=sp.kx>0;
                loglog(sp.kx(good),max(sp.SVmean(good),eps),'-','Color',cc,'LineWidth',0.8+0.7*(height(ir)-hmin)/max(eps,hspan));
                loglog(sp.kx(good),max(sp.SVeddy(good),eps),'--','Color',cc,'LineWidth',0.8+0.7*(height(ir)-hmin)/max(eps,hspan));
            end
            xlabel('k_x (cycles m^{-1})'); ylabel('S_{VV} (m^3 s^{-2})'); title([RUNS(idx(1)).crossSpec(is).name ' : V']);
        end
        sgtitle(['Cross-shore spectra (color=spread, linewidth=H_s, solid=mean, dashed=eddy): ' key],'Interpreter','none');
        add_spread_legend(uniqueSpreads,colorMap);
        exportgraphics(f,fullfile(compFigDIR,['cross_shore_spectra_' safeKey '.png']),'Resolution',220); close(f);
    end
end

fprintf('\nComparison products saved in %s\n',compFigDIR);
disp(CoeffTable);

%% ------------------------- LOCAL FUNCTIONS ---------------------------
function c=fit_through_origin(x,y)
    good=isfinite(x)&isfinite(y);
    x=x(good); y=y(good);
    if isempty(x)||sum(x.^2)<=eps, c=NaN; else, c=(x(:)'*y(:))/(x(:)'*x(:)); end
end
function r=safe_ratio(a,b)
    if ~isfinite(a)||~isfinite(b)||abs(b)<eps, r=NaN; else, r=a/b; end
end
function i=nearest_value_index(values,x)
    if isempty(values)||~isfinite(x), i=1; return; end
    [~,i]=min(abs(values-x));
end
function m=finite_max(x)
    x=x(isfinite(x)); if isempty(x), m=NaN; else, m=max(x); end
end
function add_spread_legend(spreads,cmap)
    h=gobjects(numel(spreads),1); lab=cell(numel(spreads),1);
    for k=1:numel(spreads)
        h(k)=plot(nan,nan,'o','Color',cmap(k,:),'MarkerFaceColor',cmap(k,:));
        lab{k}=sprintf('%g deg',spreads(k));
    end
    legend(h,lab,'Location','bestoutside','Title','Directional spread');
end
function s=run_label(R)
    s=sprintf('%s, H=%.2f m, spread=%g deg',R.meta.RUN,R.meta.height,R.meta.spread);
end
