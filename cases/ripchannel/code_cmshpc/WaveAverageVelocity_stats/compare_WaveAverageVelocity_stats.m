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

inputFile = fullfile(outDIR,'BulkVelocityStats_RS.mat');
zeroSpreadTolerance = 0.5;  % degrees
geometryExponent = 0.5;     % G=(Wfeeder_x/Wrip_y)^geometryExponent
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
% Model forms:
%   uRip      = c_uRip      * U_Moulton
%   sigmaRip  = c_sigmaRip  * U_Moulton
%   uRip      = c_uRip_geom * U_Moulton * G
%   sigmaRip  = c_sigma_geom* U_Moulton * G
% where G=(W_feeder,x / W_rip,y)^geometryExponent. This geometric correction
% is an exploratory hypothesis; the raw width ratio is always archived.
Coeff=struct([]);
for ig=1:nGroup
    idx=find(groupID==ig);
    idx0=idx(spread(idx)<=zeroSpreadTolerance);
    Usc=arrayfun(@(r)r.Uscale0,RUNS(idx0)).';
    u=arrayfun(@(r)r.uRip,RUNS(idx0)).';
    su=arrayfun(@(r)r.sigmaRip,RUNS(idx0)).';
    G=arrayfun(@(r)r.geometryWidthRatio^geometryExponent,RUNS(idx0)).';
    use= isfinite(Usc)&Usc>0;
    cU=fit_through_origin(Usc(use),u(use));
    cS=fit_through_origin(Usc(use),su(use));
    cUG=fit_through_origin(Usc(use).*G(use),u(use));
    cSG=fit_through_origin(Usc(use).*G(use),su(use));

    Coeff(ig).geometryKey=uniqueGeometryKeys{ig};
    Coeff(ig).nRuns=numel(idx);
    Coeff(ig).nZeroSpread=numel(idx0);
    Coeff(ig).c_uRip=cU;
    Coeff(ig).c_sigmaRip=cS;
    Coeff(ig).c_uRip_geom=cUG;
    Coeff(ig).c_sigmaRip_geom=cSG;
    Coeff(ig).meanWripY=mean(arrayfun(@(r)r.WripY_crest,RUNS(idx)),'omitnan');
    Coeff(ig).meanWfeederX=mean(arrayfun(@(r)r.WfeederX,RUNS(idx)),'omitnan');
    Coeff(ig).meanWidthRatio=mean(arrayfun(@(r)r.geometryWidthRatio,RUNS(idx)),'omitnan');

    % Attach coefficients and normalized responses to every run in this group.
    for jj=idx(:).'
        RUNS(jj).c_uRip=cU;
        RUNS(jj).c_sigmaRip=cS;
        RUNS(jj).c_uRip_geom=cUG;
        RUNS(jj).c_sigmaRip_geom=cSG;
        RUNS(jj).geometryExponent=geometryExponent;
        RUNS(jj).geometryFactorAlpha=RUNS(jj).geometryWidthRatio^geometryExponent;
        RUNS(jj).uRip_normalized= safe_ratio(RUNS(jj).uRip,cU*RUNS(jj).Uscale0);
        RUNS(jj).sigmaRip_normalized= safe_ratio(RUNS(jj).sigmaRip,cS*RUNS(jj).Uscale0);
        RUNS(jj).uRip_geom_normalized= safe_ratio(RUNS(jj).uRip,cUG*RUNS(jj).Uscale0*RUNS(jj).geometryFactorAlpha);
        RUNS(jj).sigmaRip_geom_normalized= safe_ratio(RUNS(jj).sigmaRip,cSG*RUNS(jj).Uscale0*RUNS(jj).geometryFactorAlpha);
    end
end

% Coefficient and run-summary tables.
geomKeyCol=string({Coeff.geometryKey}).';
nRunsCol=[Coeff.nRuns].'; nZeroCol=[Coeff.nZeroSpread].';
cUCol=[Coeff.c_uRip].'; cSCol=[Coeff.c_sigmaRip].';
cUGCol=[Coeff.c_uRip_geom].'; cSGCol=[Coeff.c_sigmaRip_geom].';
wripCol=[Coeff.meanWripY].'; wfeedCol=[Coeff.meanWfeederX].'; ratioCol=[Coeff.meanWidthRatio].';
CoeffTable=table(geomKeyCol,nRunsCol,nZeroCol,cUCol,cSCol,cUGCol,cSGCol,wripCol,wfeedCol,ratioCol, ...
    'VariableNames',{'Geometry','NRuns','NZeroSpread','c_uRip','c_sigmaRip','c_uRip_geom','c_sigmaRip_geom','MeanWripY_m','MeanWfeederX_m','MeanWidthRatio'});
caseCol=strings(nRun,1); runCol=strings(nRun,1); gridCol=strings(nRun,1);
for ir=1:nRun
    caseCol(ir)=string(RUNS(ir).meta.CASE); runCol(ir)=string(RUNS(ir).meta.RUN); gridCol(ir)=string(RUNS(ir).meta.gridName);
end
periodRun=arrayfun(@(r)r.meta.period,RUNS).';
RunSummary=table(caseCol,runCol,gridCol,height(:),periodRun,spread(:),channelLength(:), ...
    arrayfun(@(r)r.uRip,RUNS).',arrayfun(@(r)r.sigmaRip,RUNS).', ...
    arrayfun(@(r)r.uRip_BP,RUNS).',arrayfun(@(r)r.sigmaRip_BP,RUNS).', ...
    arrayfun(@(r)r.WripY_crest,RUNS).',arrayfun(@(r)r.WfeederX,RUNS).', ...
    arrayfun(@(r)r.geometryWidthRatio,RUNS).',arrayfun(@(r)r.domainMKE,RUNS).', ...
    arrayfun(@(r)r.domainEKE,RUNS).',arrayfun(@(r)r.Uscale0,RUNS).', ...
    'VariableNames',{'Case','Run','Grid','Hs_m','Tp_s','Spread_deg','ChannelLength_m','uRip_mps','sigmaRip_mps','uRipBP_mps','sigmaRipBP_mps','WripY_m','WfeederX_m','WidthRatio','DomainMKE','DomainEKE','UscaleMoulton'});
writetable(CoeffTable,fullfile(compFigDIR,'velocity_scaling_coefficients.csv'));
writetable(RunSummary,fullfile(compFigDIR,'run_velocity_energy_summary.csv'));
save(fullfile(outDIR,'ComparisonStats_RS.mat'),'RUNS','Coeff','CoeffTable','RunSummary','geometryExponent','zeroSpreadTolerance','-v7.3');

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

    % 4. Width-corrected scaling comparisons for both mean and pulsing.
    f=figure('Visible',graphicsVisible,'Color','w','Position',[100 100 1150 600]);
    tiledlayout(f,1,2,'TileSpacing','compact','Padding','compact');
    nexttile; hold on; grid on; box on;
    for ir=1:nRun
        ig=groupID(ir); is=nearest_value_index(uniqueSpreads,spread(ir));
        mk=markers{1+mod(ig-1,numel(markers))};
        xx=RUNS(ir).c_uRip_geom*RUNS(ir).Uscale0*RUNS(ir).geometryFactorAlpha;
        plot(xx,RUNS(ir).uRip,mk,'Color',colorMap(is,:),'MarkerSize',markerSize(ir),'LineWidth',1.2);
    end
    lim=finite_max([arrayfun(@(r)r.uRip,RUNS),arrayfun(@(r)r.Uscale0*r.c_uRip_geom*r.geometryFactorAlpha,RUNS)]);
    if isfinite(lim)&&lim>0, plot([0 lim],[0 lim],'k--'); xlim([0 lim*1.05]); ylim([0 lim*1.05]); end
    xlabel(sprintf('c_{uRip,geom} U_M (W_{feeder}/W_{rip})^{%.2f}',geometryExponent));
    ylabel('u_{Rip} (m s^{-1})'); title('Mean rip velocity');
    nexttile; hold on; grid on; box on;
    for ir=1:nRun
        ig=groupID(ir); is=nearest_value_index(uniqueSpreads,spread(ir));
        mk=markers{1+mod(ig-1,numel(markers))};
        xx=RUNS(ir).c_sigmaRip_geom*RUNS(ir).Uscale0*RUNS(ir).geometryFactorAlpha;
        plot(xx,RUNS(ir).sigmaRip,mk,'Color',colorMap(is,:),'MarkerSize',markerSize(ir),'LineWidth',1.2);
    end
    lim=finite_max([arrayfun(@(r)r.sigmaRip,RUNS),arrayfun(@(r)r.Uscale0*r.c_sigmaRip_geom*r.geometryFactorAlpha,RUNS)]);
    if isfinite(lim)&&lim>0, plot([0 lim],[0 lim],'k--'); xlim([0 lim*1.05]); ylim([0 lim*1.05]); end
    xlabel(sprintf('c_{sigma,geom} U_M (W_{feeder}/W_{rip})^{%.2f}',geometryExponent));
    ylabel('\sigma_{Rip} (m s^{-1})'); title('Rip pulsing');
    sgtitle('Exploratory geometry-adjusted scaling; color indicates directional spread');
    exportgraphics(f,fullfile(compFigDIR,'geometry_adjusted_uRip_sigmaRip_scaling.png'),'Resolution',250); close(f);

    % 4b. Normalized response using the geometry-adjusted scale.
    f=figure('Visible',graphicsVisible,'Color','w','Position',[100 100 1100 500]);
    tiledlayout(f,1,2,'TileSpacing','compact','Padding','compact');
    nexttile; hold on; grid on; box on;
    for ir=1:nRun
        ig=groupID(ir); is=nearest_value_index(uniqueSpreads,spread(ir));
        plot(spread(ir),RUNS(ir).uRip_geom_normalized,markers{1+mod(ig-1,numel(markers))}, ...
            'Color',colorMap(is,:),'MarkerSize',markerSize(ir),'LineWidth',1.1);
    end
    yline(1,'k--'); xlabel('Directional spread (deg)'); ylabel('u_{Rip}/(c_{geom} U_M G)'); title('Mean rip velocity');
    nexttile; hold on; grid on; box on;
    for ir=1:nRun
        ig=groupID(ir); is=nearest_value_index(uniqueSpreads,spread(ir));
        plot(spread(ir),RUNS(ir).sigmaRip_geom_normalized,markers{1+mod(ig-1,numel(markers))}, ...
            'Color',colorMap(is,:),'MarkerSize',markerSize(ir),'LineWidth',1.1);
    end
    yline(1,'k--'); xlabel('Directional spread (deg)'); ylabel('\sigma_{Rip}/(c_{geom} U_M G)'); title('Rip pulsing');
    sgtitle('Directional-spread response after geometric correction');
    exportgraphics(f,fullfile(compFigDIR,'geometry_adjusted_rip_response_vs_spread.png'),'Resolution',250); close(f);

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

    % 5. Geometric widths and their ratio.
    f=figure('Visible',graphicsVisible,'Color','w','Position',[100 100 1000 500]);
    tiledlayout(f,1,2,'TileSpacing','compact','Padding','compact');
    nexttile; hold on; grid on; box on;
    for ir=1:nRun
        ig=groupID(ir); is=nearest_value_index(uniqueSpreads,spread(ir));
        plot(channelLength(ir),RUNS(ir).WripY_crest,markers{1+mod(ig-1,numel(markers))},'Color',colorMap(is,:), ...
            'MarkerSize',markerSize(ir),'LineWidth',1.1);
    end
    xlabel('Channel alongshore length l_c (m)'); ylabel('Rip-jet FWHM W_{rip,y} (m)'); title('Rip jet width');
    nexttile; hold on; grid on; box on;
    for ir=1:nRun
        ig=groupID(ir); is=nearest_value_index(uniqueSpreads,spread(ir));
        plot(channelLength(ir),RUNS(ir).geometryWidthRatio,markers{1+mod(ig-1,numel(markers))},'Color',colorMap(is,:), ...
            'MarkerSize',markerSize(ir),'LineWidth',1.1);
    end
    xlabel('Channel alongshore length l_c (m)'); ylabel('W_{feeder,x}/W_{rip,y}'); title('Feeder-to-rip width ratio');
    sgtitle('Measured current widths');
    exportgraphics(f,fullfile(compFigDIR,'rip_feeder_widths.png'),'Resolution',250); close(f);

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
