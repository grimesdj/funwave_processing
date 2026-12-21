%% create compendium plot of exchange and enstrophy for a set of runs:
%
% 1) compare maximum rip-current velocity across runs:
%    a) estimate a constant scaling parameter:
%           U_moulton = c_zero_spread U_rip;
%       coefficient c_zero_spread should be estimated for each grid based on
%       the three varying wave-height runs h=0.5m, 1m, and 1.5m.
%    b) create a graphing convention:
%             grid (offshore / onshore) or just leave this?
%             channel width -> shape
%             wave height   -> size
%             spread        -> color
%
% 2) same for exchange velocity:
% 3) search for parameter to collapse directional spread
%    c) in channel
%    d) in ambient.
%
clear all
close all

%% 0) where are we looking? archiving?
rootDIR  = '/scratch/grimesdj/ripchannel/';
figDIR   = '/scratch/grimesdj/ripchannel/figures/';
outDIR   = '/scratch/grimesdj/ripchannel/mat_data/';

fin = fullfile(outDIR,'BulkVelocityStats.mat');
load(fin)

plotter=1;

addpath('/storage/cms/grimesdj_lab/grimesdj/git/funwave/code')

%% 1) grid permutations:
possible_heights  = unique(height);
possible_spreads  = unique(spread);
[possible_bar_loc, uni]  = unique(bar_location);
possible_bar_width = bar_width(uni);
possible_channel_length = unique(channel_length);

%% 1.1) plotting colors/markers:
% Spread: 
cm   = cmocean('thermal',numel(possible_spreads)+1);
cm   = cm((1:numel(possible_spreads)),:);
clrs = possible_spreads;
% height:
marker_sizes     = linspace(2,6,numel(possible_heights));
% grid:
marker_shapes    = {'<','s','>','d','o','x'};
%
line_styles      = {'-','--','.-',':','s-','d-'}

% the bar/terrace have unique x-shore locations:
% possible_bar_location = unique(bar_location);
% do not treat the bar location as a fitting parameter

varNames = {'Channel Width','N','N-fit','c_max','c_ex'};
varTypes = ["double", "double","double","double","double"];
cff      = table('Size', [0, length(varNames)], 'VariableNames',varNames,'VariableTypes',varTypes);

if plotter
    xm = 2.5;
    ym = 2.5;
    pw = 4;
    ph = 4;
    ag = 0.5;
    cw = 0.3;
    ppos  = [xm ym pw ph];
    ps    = [2*xm+(pw+ag+cw) 2*ym+ph];
    cbpos = [xm+(pw+ag), ym, cw, ph/2];
    %
    fig00  = figure('units','centimeters');
    fig00.Position(3:4)  = ps;
    set(fig00 ,'papersize',ps,'paperposition',[0 0 ps])
    ax00 = axes('units','centimeters','position',ppos);
    s00 = scatter( Uscale0, Umax, 6,'filled','color','k','MarkerFaceAlpha',0.5); hold on
    %
    fig11  = figure('units','centimeters');
    fig11.Position(3:4)  = ps;
    set(fig11 ,'papersize',ps,'paperposition',[0 0 ps])
    ax11 = axes('units','centimeters','position',ppos);
    s11 = scatter( Uscale0, Uex_channel, 6,'filled','color','k','MarkerFaceAlpha',0.5); hold on
    %
    pw2   = 8;
    ppos2 = [xm ym pw2 ph];
    cbpos2 = [xm+(pw2+ag), ym, cw, ph/2];    
    ps2   = [2*xm+pw2+ag+cw 2*ym+ph];
    fig22  = figure('units','centimeters');
    fig22.Position(3:4)  = ps2;
    set(fig22 ,'papersize',ps2,'paperposition',[0 0 ps2])
    ax22 = axes('units','centimeters','position',ppos2);
end

% -------------------------------
%% plot frequency spectra for run, and plot it...
% -------------------------------
[Pxx,f] = compute_spectra(Umax_vs_t,30,5);                    

cff_max  = nan(size(Umax));
cff_ex   = nan(size(Uex ));
perm     = 0;
for ii=1:length(possible_channel_length)
    %    for jj=1:length(possible_bar_location)
    perm = perm+1;

    % --------------------------
    %% find runs w/ current grid:
    % --------------------------
    idx0 = find(...%bar_location==possible_bar_location(jj) & ...
        channel_length==possible_channel_length(ii));
    %
    %  The 0-spread runs will be used for fit coefficient to Moulton 2017 scaling:
    idx  = find(...%bar_location==possible_bar_location(jj) & ...
        channel_length==possible_channel_length(ii) & ...
        spread<=1);
    %
    % if there's only one 0-spread run... don't perform fit.
        if numel(idx)==1
            fprintf('\n only one zero-spread case: %s, setting coefficients to 1\n',INFO(idx).runName)
            cff(perm,:) = {...%possible_bar_location(jj),...
                           possible_channel_length(ii),...
                           numel(idx0), numel(idx), 1, 1};
            cff_max(idx0)= 1;
            cff_ex(idx0) = 1;            
        else
            % --------------------------
            %% Least-squares coefficient
            % --------------------------
            tmp1        = Uscale0(idx)'\Umax(idx)';
            tmp2        = Uscale0(idx)'\Uex_channel(idx)';
            %
            cff(perm,:) = {...%possible_bar_location(jj),...
                           possible_channel_length(ii),...
                           numel(idx0), numel(idx), tmp1, tmp2};
            cff_max(idx0)= tmp1;
            cff_ex(idx0) = tmp2;
            %
            %
            % --------------------------
            %% plot Umax/Uex vs Scaling:
            % --------------------------
            if plotter
                %
                fig0  = figure('units','centimeters');
                fig0.Position(3:4)  = ps;
                set(fig0 ,'papersize',ps,'paperposition',[0 0 ps])
                ax0 = axes('units','centimeters','position',ppos);
                fig1  = figure('units','centimeters');
                fig1.Position(3:4)  = ps;
                set(fig1 ,'papersize',ps,'paperposition',[0 0 ps])
                ax1 = axes('units','centimeters','position',ppos);
                fig2  = figure('units','centimeters');
                fig2.Position(3:4)  = ps2;
                set(fig2 ,'papersize',ps2,'paperposition',[0 0 ps2])
                ax2 = axes('units','centimeters','position',ppos2);
                % --------------------------------
                %% Need to plot individually:
                % 1) color markers by spread
                % 2) choose mrkr type by grid
                % 3) size mrkr by wave-height
                N    = numel(idx0);
                for idx_now = idx0
                    [~,ibar] =ismember(bar_location(idx_now),possible_bar_loc);
                    [~,iHs ] =ismember(height(idx_now),possible_heights);
                    [~,isig] =ismember(spread(idx_now),possible_spreads);
                    %
                    figure(fig00)
                    axes(ax00)
                    plot(tmp1*Uscale0(idx_now),Umax(idx_now),marker_shapes{ibar},'markeredgecolor',cm(isig,:),'markersize',marker_sizes(iHs)), hold on
                    %
                    figure(fig11)
                    axes(ax11)                    
                    plot(tmp2*Uscale0(idx_now),Uex_channel(idx_now),marker_shapes{ibar},'markeredgecolor',cm(isig,:),'markersize',marker_sizes(iHs)), hold on
                    %
                    figure(fig0)
                    axes(ax0)
                    plot(tmp1*Uscale0(idx_now),Umax(idx_now),marker_shapes{ibar},'markeredgecolor',cm(isig,:),'markersize',marker_sizes(iHs)), hold on
                    %
                    figure(fig1)
                    axes(ax1)                    
                    plot(tmp2*Uscale0(idx_now),Uex_channel(idx_now),marker_shapes{ibar},'markeredgecolor',cm(isig,:),'markersize',marker_sizes(iHs)), hold on
                    %
                    %
                    % -------------------------------
                    %% plot frequency spectra for run, and plot it...
                    % -------------------------------
                    %                    [Pxx,f] = compute_spectra(Umax_vs_t,30,5);                    
                    figure(fig2)
                    axes(ax2)                    
                    plot(f,Pxx(:,idx_now),line_styles{ibar},'markeredgecolor',cm(isig,:),'markerfacecolor',cm(isig,:),'color',cm(isig,:),'linewidth',marker_sizes(iHs)/2), hold on
                    %
                    figure(fig22)
                    axes(ax22)                    
                    plot(f,Pxx(:,idx_now),line_styles{ibar},'markeredgecolor',cm(isig,:),'markerfacecolor',cm(isig,:),'color',cm(isig,:),'linewidth',marker_sizes(iHs)/2), hold on
                end
                %
                % ---------------------------
                %% Annotate and archive: Umax
                % ---------------------------
                figure(fig0)
                hold on,
                plot([0 1.5], [0 1.5],'--k')
                p0 = plot(-999,-999,[marker_shapes{1},'k'],-999,-999,[marker_shapes{2},'k'],-999,-999,[marker_shapes{3},'k'],-999,-999,[marker_shapes{4},'k']);
                axis equal
                grid on
                xlabel(ax0,'$c_\mathrm{rip}\mathcal{U}$ [m/s]','interpreter','latex')
                ylabel(ax0,'$u_\mathrm{rip}$ [m/s]','interpreter','latex')
                set(ax0,'xlim',[0 1.5], 'ylim',[0 1.5],'ticklabelinterpreter','latex','fontsize',10)
                plot(0.9,0.3+0.15,'ok','markersize'  ,marker_sizes(1)), text(0.95,0.3+0.15,sprintf('$H_s=%1.1f$ m',possible_heights(1)),'interpreter','latex','fontsize',5)
                plot(0.9,0.375+0.15,'ok','markersiZe',marker_sizes(2)), text(0.95,0.375+0.15,sprintf('$H_s=%1.1f$ m',possible_heights(2)),'interpreter','latex','fontsize',5)
                plot(0.9,0.45+0.15,'ok','markersize' ,marker_sizes(3)),text(0.95,0.45+0.15,sprintf('$H_s=%1.1f$ m',possible_heights(3)),'interpreter','latex','fontsize',5)
                %
                leg=legend(p0,{['$x_c=$',num2str(possible_bar_loc(1),'%3.0f'), ' $w_c=$',num2str(possible_bar_width(1),'%2.1f')],...
                               ['$x_c=$',num2str(possible_bar_loc(2),'%3.0f'), ' $w_c=$',num2str(possible_bar_width(2),'%2.1f')],...
                               ['$x_c=$',num2str(possible_bar_loc(3),'%3.0f'), ' $w_c=$',num2str(possible_bar_width(3),'%2.1f')],...
                               ['$x_c=$',num2str(possible_bar_loc(4),'%3.0f'), ' $w_c=$',num2str(possible_bar_width(4),'%2.1f')],...
                              },'interpreter','latex','fontsize',4,'location','southeast');
                leg.ItemTokenSize = [7; 3];
                %
                cb = axes('units','centimeters','position',cbpos);
                imagesc(0,(1:size(cm,1))-0.5,reshape(cm,size(cm,1),1,3))
                set(cb,'ylim',[0 size(cm,1)],'ytick',(1:size(cm,1))-0.5,'yticklabel',num2str(possible_spreads'),...
                       'yaxislocation','right','xaxislocation','top','ydir','normal','xtick',[],'tickdir','out',...
                       'ticklabelinterpreter','latex','fontsize',8,'ticklength',4*get(cb,'ticklength'))
                xlabel(cb,'$\sigma_\theta$ [$^\circ$]','interpreter','latex','horizontalalignment','left')
                %
                figname = sprintf([figDIR,filesep,'Umax_total_vs_Uscale_lc_%d_m.pdf'],possible_channel_length(ii));
                exportgraphics(fig0,figname)
                close(fig0)
                %
                % --------------------------
                %% Annotate and archive: Uex
                % --------------------------
                figure(fig1)
                hold on,
                plot([0 1.5], [0 1.5],'--k')
                p0 = plot(-999,-999,marker_shapes{1},-999,-999,marker_shapes{2},-999,-999,marker_shapes{3},-999,-999,marker_shapes{4},'markeredgecolor','k');
                axis equal
                grid on
                xlabel(ax1,'$c_\mathrm{ex}\mathcal{U}$ [m/s]','interpreter','latex')
                ylabel(ax1,'$U_\mathrm{ex}$ [m/s]','interpreter','latex')
                set(ax1,'xlim',[0 0.5], 'ylim',[0 0.5],'ticklabelinterpreter','latex','fontsize',10)
% $$$                 plot(0.6,0.3,'ok','markersize'  ,marker_sizes(1)), text(0.65,0.3,sprintf('$H_s=%1.1f$ m',possible_heights(1)),'interpreter','latex','fontsize',5)
% $$$                 plot(0.6,0.375,'ok','markersiZe',marker_sizes(2)), text(0.65,0.375,sprintf('$H_s=%1.1f$ m',possible_heights(2)),'interpreter','latex','fontsize',5)
% $$$                 plot(0.6,0.45,'ok','markersize' ,marker_sizes(3)),text(0.65,0.45,sprintf('$H_s=%1.1f$ m',possible_heights(3)),'interpreter','latex','fontsize',5)
% $$$                 %
% $$$                 leg=legend(p0,{['$x_c=$',num2str(possible_bar_loc(1),'%3.0f'), ' $w_c=$',num2str(possible_bar_width(1),'%2.1f')],...
% $$$                                ['$x_c=$',num2str(possible_bar_loc(2),'%3.0f'), ' $w_c=$',num2str(possible_bar_width(2),'%2.1f')],...
% $$$                                ['$x_c=$',num2str(possible_bar_loc(3),'%3.0f'), ' $w_c=$',num2str(possible_bar_width(3),'%2.1f')],...
% $$$                                ['$x_c=$',num2str(possible_bar_loc(4),'%3.0f'), ' $w_c=$',num2str(possible_bar_width(4),'%2.1f')],...
% $$$                               },'interpreter','latex','fontsize',5,'location','southeast');
% $$$                 leg.ItemTokenSize = [15; 9];
                %
                cb = axes('units','centimeters','position',cbpos);
                imagesc(0,(1:size(cm,1))-0.5,reshape(cm,size(cm,1),1,3))
                set(cb,'ylim',[0 size(cm,1)],'ytick',(1:size(cm,1))-0.5,'yticklabel',num2str(possible_spreads'),...
                       'yaxislocation','right','xaxislocation','top','ydir','normal','xtick',[],'tickdir','out',...
                       'ticklabelinterpreter','latex','fontsize',8,'ticklength',4*get(cb,'ticklength'))
                xlabel(cb,'$\sigma_\theta$ [$^\circ$]','interpreter','latex','horizontalalignment','left')
                
                figname = sprintf([figDIR,filesep,'Uex_vs_Uscale_lc_%d_m.pdf'],possible_channel_length(ii));
                exportgraphics(fig1,figname)
                close(fig1)
                %
                % ---------------------------
                %% Annotate and archive: Umax spectra
                % ---------------------------
                figure(fig2)
                hold on,
                p0 = plot(-999+[0 1],-999+[0 1],[line_styles{1},'k'],-999+[0 1],-999+[0 1],[line_styles{2},'k'],-999+[0 1],-999+[0 1],[line_styles{3},'k'],-999+[0 1],-999+[0 1],[line_styles{4},'k']);
% $$$                 axis equal
                grid on
                xlabel(ax2,'$f$ [Hz]','interpreter','latex')
                ylabel(ax2,'$S(u_\mathrm{rip})$ [(m/s)$^2$/Hz]','interpreter','latex')
                set(ax2,'xlim',[0 range(f(:))], 'ylim',[0 1.1*range(Pxx(:))],'ticklabelinterpreter','latex','fontsize',10)
                rngx = range(f);
                rngy = range(Pxx(:));
                plot(0.75*rngx+[0 0.03],(0.450)*rngy,'ok','markersize',marker_sizes(1)), text(0.8*rngx,(0.450)*rngy,sprintf('$H_s=%1.1f$ m',possible_heights(1)),'interpreter','latex','fontsize',5)
                plot(0.75*rngx+[0 0.03],(0.525)*rngy,'ok','markersize',marker_sizes(2)), text(0.8*rngx,(0.525)*rngy,sprintf('$H_s=%1.1f$ m',possible_heights(2)),'interpreter','latex','fontsize',5)
                plot(0.75*rngx+[0 0.03],(0.600)*rngy,'ok','markersize',marker_sizes(3)), text(0.8*rngx,(0.600)*rngy,sprintf('$H_s=%1.1f$ m',possible_heights(3)),'interpreter','latex','fontsize',5)
                %
                ax2.XAxis.Scale = 'log';
                ax2.YAxis.Scale = 'log';
                leg=legend(p0,{['$x_c=$',num2str(possible_bar_loc(1),'%3.0f'), ' $w_c=$',num2str(possible_bar_width(1),'%2.1f')],...
                               ['$x_c=$',num2str(possible_bar_loc(2),'%3.0f'), ' $w_c=$',num2str(possible_bar_width(2),'%2.1f')],...
                               ['$x_c=$',num2str(possible_bar_loc(3),'%3.0f'), ' $w_c=$',num2str(possible_bar_width(3),'%2.1f')],...
                               ['$x_c=$',num2str(possible_bar_loc(4),'%3.0f'), ' $w_c=$',num2str(possible_bar_width(4),'%2.1f')],...
                              },'interpreter','latex','fontsize',4,'location','southeast');
                leg.ItemTokenSize = [7; 3];
                %
                cb = axes('units','centimeters','position',cbpos2);
                imagesc(0,(1:size(cm,1))-0.5,reshape(cm,size(cm,1),1,3))
                set(cb,'ylim',[0 size(cm,1)],'ytick',(1:size(cm,1))-0.5,'yticklabel',num2str(possible_spreads'),...
                       'yaxislocation','right','xaxislocation','top','ydir','normal','xtick',[],'tickdir','out',...
                       'ticklabelinterpreter','latex','fontsize',8,'ticklength',4*get(cb,'ticklength'))
                xlabel(cb,'$\sigma_\theta$ [$^\circ$]','interpreter','latex','horizontalalignment','left')
                %
                figname = sprintf([figDIR,filesep,'Umax_vs_frequency_spectra_lc_%d_m.pdf'],possible_channel_length(ii));
                exportgraphics(fig2,figname)
                close(fig2)
            end
        end
        %    end
end

disp('\n')    
disp(cff)


if plotter
    % --------------------------
    %% Annotate and archive: Umax ALL
    % --------------------------
    figure(fig00)
    hold on,
    plot([0 1.5], [0 1.5],'--k')
    p0 = plot(-999,-999,[marker_shapes{1},'k'],-999,-999,[marker_shapes{2},'k'],-999,-999,[marker_shapes{3},'k'],-999,-999,[marker_shapes{4},'k']);
    axis equal
    grid on
    xlabel(ax00,'$c_\mathrm{rip}\mathcal{U}$ [m/s]','interpreter','latex')
    ylabel(ax00,'$u_\mathrm{rip}$ [m/s]','interpreter','latex')
    set(ax00,'xlim',[0 1.5], 'ylim',[0 1.5],'ticklabelinterpreter','latex','fontsize',10)
    plot(0.75,0.3+0.15,'ok','markersize'  ,marker_sizes(1)), text(0.8,0.3+0.15,sprintf('$H_s=%1.1f$ m',possible_heights(1)),'interpreter','latex','fontsize',5)
    plot(0.75,0.375+0.15,'ok','markersiZe',marker_sizes(2)), text(0.8,0.375+0.15,sprintf('$H_s=%1.1f$ m',possible_heights(2)),'interpreter','latex','fontsize',5)
    plot(0.75,0.45+0.15,'ok','markersize' ,marker_sizes(3)),text(0.8,0.45+0.15,sprintf('$H_s=%1.1f$ m',possible_heights(3)),'interpreter','latex','fontsize',5)
    %
    leg=legend(p0,{['$x_c=$',num2str(possible_bar_loc(1),'%3.0f'), ' $w_c=$',num2str(possible_bar_width(1),'%2.1f')],...
                   ['$x_c=$',num2str(possible_bar_loc(2),'%3.0f'), ' $w_c=$',num2str(possible_bar_width(2),'%2.1f')],...
                   ['$x_c=$',num2str(possible_bar_loc(3),'%3.0f'), ' $w_c=$',num2str(possible_bar_width(3),'%2.1f')],...
                   ['$x_c=$',num2str(possible_bar_loc(4),'%3.0f'), ' $w_c=$',num2str(possible_bar_width(4),'%2.1f')],...
                  },'interpreter','latex','fontsize',4,'location','southeast');
    leg.ItemTokenSize = [7; 3];
    %
    cb = axes('units','centimeters','position',cbpos);
    imagesc(0,(1:size(cm,1))-0.5,reshape(cm,size(cm,1),1,3))
    set(cb,'ylim',[0 size(cm,1)],'ytick',(1:size(cm,1))-0.5,'yticklabel',num2str(possible_spreads'),...
           'yaxislocation','right','xaxislocation','top','ydir','normal','xtick',[],'tickdir','out',...
           'ticklabelinterpreter','latex','fontsize',8,'ticklength',4*get(cb,'ticklength'))
    xlabel(cb,'$\sigma_\theta$ [$^\circ$]','interpreter','latex','horizontalalignment','left')
    %
    figname = [figDIR,filesep,'Umax_total_vs_Uscale_all.pdf'];
    exportgraphics(fig00,figname)
    %
    % --------------------------
    %% Annotate and archive: Uex ALL
    % --------------------------
    figure(fig11)
    hold on,
    plot([0 1.5], [0 1.5],'--k')
    p0 = plot(-999,-999,marker_shapes{1},-999,-999,marker_shapes{2},-999,-999,marker_shapes{3},-999,-999,marker_shapes{4},'markeredgecolor','k');
    axis equal
    grid on
    xlabel(ax11,'$c_\mathrm{ex}\mathcal{U}$ [m/s]','interpreter','latex')
    ylabel(ax11,'$U_\mathrm{ex}$ [m/s]','interpreter','latex')
    set(ax11,'xlim',[0 0.5], 'ylim',[0 0.5],'ticklabelinterpreter','latex','fontsize',10)
    %
    cb = axes('units','centimeters','position',cbpos);
    imagesc(0,(1:size(cm,1))-0.5,reshape(cm,size(cm,1),1,3))
    set(cb,'ylim',[0 size(cm,1)],'ytick',(1:size(cm,1))-0.5,'yticklabel',num2str(possible_spreads'),...
           'yaxislocation','right','xaxislocation','top','ydir','normal','xtick',[],'tickdir','out',...
           'ticklabelinterpreter','latex','fontsize',8,'ticklength',4*get(cb,'ticklength'))
    xlabel(cb,'$\sigma_\theta$ [$^\circ$]','interpreter','latex','horizontalalignment','left')
    
    figname = [figDIR,filesep,'Uex_vs_Uscale_all.pdf'];
    exportgraphics(fig11,figname)

    % ---------------------------
    %% Annotate and archive: Umax spectra-all
    % ---------------------------
    figure(fig22)
    hold on,
    p0 = plot(-999+[0 1],-999+[0 1],[line_styles{1},'k'],-999+[0 1],-999+[0 1],[line_styles{2},'k'],-999+[0 1],-999+[0 1],[line_styles{3},'k'],-999+[0 1],-999+[0 1],[line_styles{4},'k']);
% $$$     axis equal
    grid on
    xlabel(ax22,'$f$ [Hz]','interpreter','latex')
    ylabel(ax22,'$S(u_\mathrm{rip})$ [(m/s)$^2$/Hz]','interpreter','latex')
    set(ax22,'xlim',[0 range(f(:))], 'ylim',[0 1.1*range(Pxx(:))],'ticklabelinterpreter','latex','fontsize',10)
    rngx = range(f);
    rngy = range(Pxx(:));
    plot(0.75*rngx+[0 0.03],(0.450)*rngy,'-k','markersize',marker_sizes(1)), text(0.8*rngx,(0.450)*rngy,sprintf('$H_s=%1.1f$ m',possible_heights(1)),'interpreter','latex','fontsize',5)
    plot(0.75*rngx+[0 0.03],(0.525)*rngy,'-k','markersize',marker_sizes(2)), text(0.8*rngx,(0.525)*rngy,sprintf('$H_s=%1.1f$ m',possible_heights(2)),'interpreter','latex','fontsize',5)
    plot(0.75*rngx+[0 0.03],(0.600)*rngy,'-k','markersize',marker_sizes(3)), text(0.8*rngx,(0.600)*rngy,sprintf('$H_s=%1.1f$ m',possible_heights(3)),'interpreter','latex','fontsize',5)
    %
    leg=legend(p0,{['$x_c=$',num2str(possible_bar_loc(1),'%3.0f'), ' $w_c=$',num2str(possible_bar_width(1),'%2.1f')],...
                   ['$x_c=$',num2str(possible_bar_loc(2),'%3.0f'), ' $w_c=$',num2str(possible_bar_width(2),'%2.1f')],...
                   ['$x_c=$',num2str(possible_bar_loc(3),'%3.0f'), ' $w_c=$',num2str(possible_bar_width(3),'%2.1f')],...
                   ['$x_c=$',num2str(possible_bar_loc(4),'%3.0f'), ' $w_c=$',num2str(possible_bar_width(4),'%2.1f')],...
                  },'interpreter','latex','fontsize',4,'location','southeast');
    leg.ItemTokenSize = [7; 3];
    %
    cb = axes('units','centimeters','position',cbpos2);
    imagesc(0,(1:size(cm,1))-0.5,reshape(cm,size(cm,1),1,3))
    set(cb,'ylim',[0 size(cm,1)],'ytick',(1:size(cm,1))-0.5,'yticklabel',num2str(possible_spreads'),...
           'yaxislocation','right','xaxislocation','top','ydir','normal','xtick',[],'tickdir','out',...
           'ticklabelinterpreter','latex','fontsize',8,'ticklength',4*get(cb,'ticklength'))
    xlabel(cb,'$\sigma_\theta$ [$^\circ$]','interpreter','latex','horizontalalignment','left')
    %
    figname = [figDIR,filesep,'Umax_frequency_spectra_all.pdf'];
    exportgraphics(fig22,figname)
    
    % ------------------------------------------------
    %% Plot the fit coefficients vs channel length
    % ------------------------------------------------    
    fig2  = figure('units','centimeters');
    fig2.Position(3:4)  = ps;
    set(fig2 ,'papersize',ps,'paperposition',[0 0 ps])
    ax2 = axes('units','centimeters','position',ppos);
    p1 = plot( possible_channel_length, table2array(cff(:,4)),'or','markerfacecolor','r'); hold on
    p2 = plot( possible_channel_length, table2array(cff(:,5)),'ob','markerfacecolor','b'); hold on
    hold on,
    p3 = plot( possible_channel_length, mean(possible_bar_loc-50)./possible_channel_length, '--k');
    ylabel(ax2,'$c$','interpreter','latex')
    xlabel(ax2,'$l_c$ [m]','interpreter','latex')
    set(ax2,'ticklabelinterpreter','latex','fontsize',10)
    leg = legend([p1 p2 p3], {'$c_\mathrm{rip}$','$c_\mathrm{ex}$', '$\bar{x}_c/l_c$'},'interpreter','latex','location','northeast','fontsize',4);
    leg.ItemTokenSize = [7; 3];
    figname = [figDIR,filesep,'Uscale_coefficient.pdf'];
    exportgraphics(fig2,figname)

    
end


return
exit
%------------------------------------%
%%  OLD Code from OSM26
%------------------------------------%

%% size for height
possible_heights = [0.5 1.0 1.5];
marker_sizes     = [2 4 6];
cm_height = cmocean('thermal',4);
cm_height = cm_height(1:end-1,:);

%% colormap for directional spread:
possible_spreads = [0 2 4 10 20];
N = length(possible_spreads);
cm = cmocean('thermal',N+1);
cm = cm(1:N,:);

%% markers for bathymetry:
possible_bathy = {'barRip0','barRip1','terRip1'};
bathy_markers  = {'o','s','d'};

%% 1) need a list of run-directories
NAMES    = {'highRip-barRip0-s00','highRip-barRip1-s00','highRip-terRip1-s00','highRip-terRip1-s10','highRip-barRip1-s10','highRip-barRip0-s10','spreadRip-barRip0','spreadRip-barRip1','spreadRip-terRip1'};

%% 2) velocity scales based on high-rip evolution:
BATHY = {};
C_MOD = {};% scales based on modeled
C_EST = {};% scales based on offshore
C_EST_EX = {};% scales based on zero-spread for exchange
C_EST_RMS = {};% scales based on zero-spread for exchange


% figure parameters
xm = 2.5;
ym = 2.5;
pw = 4;
ph = 4;
ag = 0.5;
ppos1  = [xm       ym         pw ph];
cbpos  = [xm+pw+ag ym       ag ph/2];
ps     = [2*xm+pw+6*ag  2*ym+(ag+ph)];

fig0 = figure('units','centimeters');% < max(u)  > vs Uscale
fig0.Position(3:4)=ps;
set(fig0,'papersize',ps,'paperposition',[0 0 ps])
ax0 = axes('units','centimeters','position',ppos1);
%
fig1 = figure('units','centimeters');% < max(Uex)> vs Uscale
fig1.Position(3:4)=ps;
set(fig1,'papersize',ps,'paperposition',[0 0 ps])
ax1 = axes('units','centimeters','position',ppos1);

fig2 = figure;% < max(u)  >/Uscale_offshore vs Spread/Hs
fig3 = figure;% < max(u)  >/Uscale_observed vs Spread/Hs
fig4 = figure;% Uscale_observed vs Uscale_offshore
fig5 = figure;% Uex vs Uscale_offshore
fig6 = figure;% Urms vs Uscale_offshore
for nn = 1:length(NAMES)
    NAME     = NAMES{nn}
switch NAME
  case 'uniRip-ter2D'
    runIDs   = {'uniRip','uniRip','uniRip','uniRip'};
    run_dirs = {'ter2D_h10t10s02d00','ter2D_h10t10s04d00','ter2D_h10t10s10d00','ter2D_h10t10s20d00'};
    cblbl    = {'2','4','10','20'};
    cbttl    = '$\sigma_\theta$ [$^\circ$]';
  case 'uniRip-bar2D'
    runIDs   = {'uniRip','uniRip','uniRip','uniRip'};
    run_dirs = {'bar2D_h10t10s02d00','bar2D_h10t10s04d00','bar2D_h10t10s10d00','bar2D_h10t10s20d00'};
    cblbl    = {'2','4','10','20'};
    cbttl    = '$\sigma_\theta$ [$^\circ$]';
  case 'highRip-barRip0-s00'
    runIDs   = {'highRip','spreadRip','highRip'};
    run_dirs = {'barRip0_h05t10s00d00','barRip0_h10t10s00d00','barRip0_h15t10s00d00'};
    cblbl    = {'0.5','1','1.5'};
    cbttl    = '$H_\mathrm{s}$ [m]';
  case 'highRip-barRip1-s00'
    runIDs   = {'highRip','spreadRip','highRip'};   
    run_dirs = {'barRip1_h05t10s00d00','barRip1_h10t10s00d00','barRip1_h15t10s00d00'};
    cblbl    = {'0.5','1','1.5'};
    cbttl    = '$H_\mathrm{s}$ [m]';
  case 'highRip-terRip1-s00'
    runIDs   = {'highRip','spreadRip','highRip'};   
    run_dirs = {'terRip1_h05t10s00d00','terRip1_h10t10s00d00','terRip1_h15t10s00d00'};
    cblbl    = {'0.5','1','1.5'};
    cbttl    = '$H_\mathrm{s}$ [m]';
  case 'highRip-barRip0-s10'
    runIDs   = {'highRip','spreadRip','highRip'};    
    run_dirs = {'barRip0_h05t10s10d00','barRip0_h10t10s10d00','barRip0_h15t10s10d00'};
    cblbl    = {'0.5','1','1.5'};
    cbttl    = '$H_\mathrm{s}$ [m]';
  case 'highRip-barRip1-s10'
    runIDs   = {'highRip','spreadRip','highRip'};    
    run_dirs = {'barRip1_h05t10s10d00','barRip1_h10t10s10d00','barRip1_h15t10s10d00'};
    cblbl    = {'0.5','1','1.5'};
    cbttl    = '$H_\mathrm{s}$ [m]';
  case 'highRip-terRip1-s10'
    runIDs   = {'highRip','spreadRip','highRip'};    
    run_dirs = {'terRip1_h05t10s10d00','terRip1_h10t10s10d00','terRip1_h15t10s10d00'};
    cblbl    = {'0.5','1','1.5'};
    cbttl    = '$H_\mathrm{s}$ [m]';
  case 'spreadRip-barRip0'
    runIDs   = {'spreadRip','spreadRip','spreadRip','spreadRip','spreadRip'};
    run_dirs = {'barRip0_h10t10s00d00','barRip0_h10t10s02d00','barRip0_h10t10s04d00','barRip0_h10t10s10d00','barRip0_h10t10s20d00'};
    cblbl    = {'0','2','4','10','20'};
    cbttl    = '$\sigma_\theta$ [$^\circ$]';
  case 'spreadRip-barRip1'
    runIDs   = {'spreadRip','spreadRip','spreadRip','spreadRip','spreadRip'};
    run_dirs = {'barRip1_h10t10s00d00','barRip1_h10t10s02d00','barRip1_h10t10s04d00','barRip1_h10t10s10d00','barRip1_h10t10s20d00'};
    cblbl    = {'0','2','4','10','20'};
    cbttl    = '$\sigma_\theta$ [$^\circ$]';
  case 'spreadRip-terRip1'
    runIDs   = {'spreadRip','spreadRip','spreadRip','spreadRip','spreadRip'};
    run_dirs = {'terRip1_h10t10s00d00','terRip1_h10t10s02d00','terRip1_h10t10s04d00','terRip1_h10t10s10d00','terRip1_h10t10s20d00'};
    cblbl    = {'0','2','4','10','20'};
    cbttl    = '$\sigma_\theta$ [$^\circ$]';
end



dat = load([outDIR,'BulkVelocityStats_',NAME,'.mat']);
%
%
% marker size, depends on wave-height:
height      = dat.height;
marker_size = 1+4*height;
spread      = dat.spread;

split_name = split(NAME,'-')
if ismember('highRip',split_name) & ismember('s00',split_name)
    %% for safety... don't divide by zero:
    tmp = dat.Umax'\dat.Uscale';
    BATHY = cat(1,BATHY,split_name{2});
    C_MOD = cat(1,C_MOD,1/tmp);
    clear Uscale0
    for jj=1:length(dat.height)
        %%
        %% Plot Moulton's scaling:
        g = 9.8;
        gam = 0.35;
        %% Kludge to find bar-crest:
        icrest = find(dat.x>=dat.bar_location(jj),1,'first');
        hcrest = 0.03*(dat.x(icrest)-50)-dat.bar_amplitude(jj).*exp(-0.5.*((dat.x(icrest)-dat.bar_location(jj))./dat.bar_width(jj)).^2);
        %
        %% attempt 1 to estimate Hbr:
        k0 = wavenumber_FunwaveTVD(2*pi/dat.period(jj),9);
        disper0 = sqrt(g.*k0.*tanh(k0.*9));
        dwdk_full0 = 0.5*(g*tanh(k0.*9) + g*k0.*9.*sech(k0.*9).^2)./disper0;
        Hbr0 = nthroot( dat.height(jj).^4.*dwdk_full0.^2.*(gam/g), 5);
% $$$         %% attempt 2 to estimate Hbr
% $$$         k  = wavenumber_FunwaveTVD(2*pi/dat.period(jj),dat.h0);
% $$$         disper = sqrt(g.*k.*tanh(k.*dat.h0));
% $$$         dwdk_full = 0.5*(g*tanh(k.*dat.h0) + g*k.*dat.h0.*sech(k.*dat.h0).^2)./disper;
% $$$         Hshoal = real(sqrt( dat.height(jj).^2.*dwdk_full(end)./dwdk_full ));
% $$$         Hmax   = 0.88./k.*tanh(gam*k.*dat.h0/0.88);
% $$$         ibrk   = find(Hshoal>=Hmax,1,'last');
% $$$         Hbr = Hmax(ibrk);
        dETA_moulton0 = -gam.^2/16.*(cosd(dat.direction(jj)).^2 + 0.5).*max(Hbr0/gam-hcrest,0);
% $$$         dETA_moulton1 = -gam.^2/16.*(cosd(dat.direction(jj)).^2 + 0.5).*max(Hbr/gam-hcrest ,0);       
        Uscale0(jj) = sqrt(-2*g*dETA_moulton0);
% $$$         Uscale1(jj) = sqrt(-2*g*dETA_moulton1);       
%
%
%
        %% compile exchange velocities to scale zero-spread
        iX  = find(dat.x>=dat.Xke_max(jj),1,'first');
        Uex(jj) = dat.Uex_channel(iX,jj);
        
        %%
    end
    tmp   = Uscale0/dat.Umax;
    C_EST = cat(1,C_EST,1/tmp);
    
    tmp = Uscale0/dat.Uke_channel_max;
    C_EST_RMS = cat(1,C_EST_RMS,1/tmp);

    tmp   = Uscale0/Uex;
    C_EST_EX  = cat(1,C_EST_EX,1/tmp);
end


for jj=1:length(spread)

   str = split(dat.run_dirs{jj},'_');
   [~,idx_bathy] = ismember(str{1},possible_bathy);
   idx_spread = find(possible_spreads==spread(jj));
   idx_height = find(possible_heights==height(jj));   

   [~,idx_Uscale] = ismember(str{1},BATHY);

   %% Plot Moulton's scaling:
   g = 9.8;
   gam = 0.35;
   %% Kludge to find bar-crest:
   icrest = find(dat.x>=dat.bar_location(jj),1,'first');
   hcrest = 0.03*(dat.x(icrest)-50)-dat.bar_amplitude(jj).*exp(-0.5.*((dat.x(icrest)-dat.bar_location(jj))./dat.bar_width(jj)).^2);
   %% attempt 1 to estimate Hbr:
   k0 = wavenumber_FunwaveTVD(2*pi/dat.period(jj),9);
   disper0 = sqrt(g.*k0.*tanh(k0.*9));
   dwdk_full0 = 0.5*(g*tanh(k0.*9) + g*k0.*9.*sech(k0.*9).^2)./disper0;
   Hbr0 = nthroot( dat.height(jj).^4.*dwdk_full0.^2.*(gam/g), 5);
   dETA_moulton0 = -gam.^2/16.*(cosd(dat.direction(jj)).^2 + 0.5).*max(Hbr0/gam-hcrest,0);
   Uscale0 = sqrt(-2*g*dETA_moulton0);
   
   figure(fig0)
   hold on,
   plot( Uscale0.*C_EST{idx_Uscale}, dat.Umax(jj),bathy_markers{idx_bathy},'markersize',marker_size(jj),'markeredgecolor',cm(idx_spread,:))%'markerfacecolor',cm(idx_spread,:),

   figure(fig1)
   hold on,
   disp('kludging location of Uex')
   % UexMax = max(dat.Uex_channel(:,jj).*(dat.x>110));
   %   iX = find(x>=dat.bar_location(jj),1,'first');
   iX  = find(dat.x>=dat.Xke_max(jj),1,'first');
   Uex = dat.Uex_channel(iX,jj);
   plot( Uscale0.*C_EST_EX{idx_Uscale}, Uex,bathy_markers{idx_bathy},'markersize',marker_size(jj),'markeredgecolor',cm(idx_spread,:))% ,'markerfacecolor',cm(idx_spread,:)


   
   figure(fig2)
   hold on,
   plot(dat.spread(jj),dat.Umax(jj)./(C_MOD{idx_Uscale}*dat.Uscale(jj)),bathy_markers{idx_bathy},'markerfacecolor',cm_height(idx_height,:),'markeredgecolor',cm_height(idx_height,:))
   yline(1,'--r')
   
   figure(fig3)
   hold on,
   plot(dat.spread(jj),dat.Umax(jj)./(C_EST{idx_Uscale}*Uscale0),bathy_markers{idx_bathy},'markerfacecolor',cm_height(idx_height,:),'markeredgecolor',cm_height(idx_height,:))
   yline(1,'--r')

   figure(fig4)
   hold on,
   plot((C_EST{idx_Uscale}*Uscale0),(C_MOD{idx_Uscale}*dat.Uscale(jj)),bathy_markers{idx_bathy},'markersize',marker_size(jj),'markerfacecolor',cm(idx_spread,:),'markeredgecolor',cm(idx_spread,:))

   
   figure(fig5)
   hold on,
   plot(dat.spread(jj),Uex./(C_EST_EX{idx_Uscale}*Uscale0),bathy_markers{idx_bathy},'markerfacecolor',cm_height(idx_height,:),'markeredgecolor',cm_height(idx_height,:))


   figure(fig6)
   hold on,
   plot(dat.spread(jj),dat.Uke_channel_max(jj)./(C_EST_RMS{idx_Uscale}*Uscale0),bathy_markers{idx_bathy},'markerfacecolor',cm_height(idx_height,:),'markeredgecolor',cm_height(idx_height,:))

end


% $$$ fig = figure;
% $$$ plot(spread,dat.Uscale,'xk',spread,Uscale0,'sb',spread,Uscale1,'or')

end


figure(fig0)
hold on,
plot([0 1.5], [0 1.5],'--k')
p0 = plot(-999,-999,'ok',-999,-999,'dk',-999,-999,'sk');
axis equal
grid on
xlabel(ax0,'$\mathcal{U}$ [m/s]','interpreter','latex')
ylabel(ax0,'$u_\mathrm{rip}$ [m/s]','interpreter','latex')
set(ax0,'xlim',[0 1], 'ylim',[0 1],'ticklabelinterpreter','latex','fontsize',10)
plot(0.6,0.3,'ok','markersize'  ,marker_sizes(1)), text(0.65,0.3,sprintf('$H_s=%1.1f$ m',possible_heights(1)),'interpreter','latex','fontsize',5)
plot(0.6,0.375,'ok','markersiZe',marker_sizes(2)), text(0.65,0.375,sprintf('$H_s=%1.1f$ m',possible_heights(2)),'interpreter','latex','fontsize',5)
plot(0.6,0.45,'ok','markersize' ,marker_sizes(3)),text(0.65,0.45,sprintf('$H_s=%1.1f$ m',possible_heights(3)),'interpreter','latex','fontsize',5)

legend(p0,{'Barred 100-m','Barred 50-m','Terraced 50-m'},'interpreter','latex','fontsize',5,'location','southeast')
% $$$ 
% $$$ colormap(cm)
% $$$ cb = colorbar; caxis([0 N])
% $$$ ylabel(cb,'$\sigma_\theta$','interpreter','latex')
% $$$ pos = get(ax,'Position');
% $$$ set(cb,'ylim',[0 N],'ytick',(1:N)-0.5,'yticklabel',num2str(possible_spreads'),'tickdir','out','ticklabelinterpreter','latex','fontsize',8)
% $$$ cb.Position(4) = 0.5*cb.Position(4);
% $$$ ax.Position = pos;
cb = axes('units','centimeters','position',cbpos);
imagesc(0,(1:N)-0.5,reshape(cm,N,1,3))
set(cb,'ylim',[0 N],'ytick',(1:N)-0.5,'yticklabel',num2str(possible_spreads'),'yaxislocation','right','xaxislocation','top','ydir','normal','xtick',[],'tickdir','out','ticklabelinterpreter','latex','fontsize',8,'ticklength',4*get(cb,'ticklength'))
xlabel(cb,'$\sigma_\theta$ [$^\circ$]','interpreter','latex','horizontalalignment','left')

figname = [figDIR,filesep,'Umax_total_vs_Uscale_all.pdf']
exportgraphics(fig0,figname)


figure(fig1)
hold on,
plot([0 1.5], [0 1.5],'--k')
p0 = plot(-999,-999,'ok',-999,-999,'dk',-999,-999,'sk');
grid on
xlabel('$c_\mathrm{ex}\mathcal{U}$ [m/s]','interpreter','latex')
ylabel('$U_\mathrm{ex}$ [m/s]','interpreter','latex')
set(ax1,'xlim',[0 0.2], 'ylim',[0 0.2],'ticklabelinterpreter','latex','fontsize',10,'dataaspectratio',[1 1 1],'plotboxaspectratio',[1 1 1])
% $$$ plot(0.125,0.06  ,'ok','markersize',6) ,  text(0.13,0.06, sprintf('$H_s=%1.1f$ m',possible_heights(1)),'interpreter','latex','fontsize',8)
% $$$ plot(0.125,0.08  ,'ok','markersiZe',8) ,  text(0.13,0.08,sprintf('$H_s=%1.1f$ m',possible_heights(2)),'interpreter','latex','fontsize',8)
% $$$ plot(0.125,0.1   ,'ok','markersize',10),  text(0.13,0.1 ,  sprintf('$H_s=%1.1f$ m',possible_heights(3)),'interpreter','latex','fontsize',8)

% $$$ legend(p0,{'Barred 100-m','Barred 50-m','Terraced 50-m'},'interpreter','latex','fontsize',8,'location','southeast')

% $$$ colormap(cm)
% $$$ cb = colorbar; caxis([0 N])
% $$$ ylabel(cb,'$\sigma_\theta$','interpreter','latex')
% $$$ pos = get(ax,'Position');
% $$$ set(cb,'ylim',[0 N],'ytick',(1:N)-0.5,'yticklabel',num2str(possible_spreads'),'tickdir','out','ticklabelinterpreter','latex','fontsize',8)
% $$$ cb.Position(4) = 0.5*cb.Position(4);
% $$$ ax.Position = pos;

cb = axes('units','centimeters','position',cbpos);
imagesc(0,(1:N)-0.5,reshape(cm,N,1,3))
set(cb,'ylim',[0 N],'ytick',(1:N)-0.5,'yticklabel',num2str(possible_spreads'),'yaxislocation','right','xaxislocation','top','ydir','normal','xtick',[],'tickdir','out','ticklabelinterpreter','latex','fontsize',8,'ticklength',4*get(cb,'ticklength'))
xlabel(cb,'$\sigma_\theta$ [$^\circ$]','interpreter','latex','horizontalalignment','left')

figname = [figDIR,filesep,'Uex_total_vs_Uscale_all.pdf']
exportgraphics(fig1,figname)



figure(fig2)
ax = gca;
p0 = plot(-999,-999,'ok',-999,-999,'dk',-999,-999,'sk');
grid on
xlabel('$\sigma_\theta$','interpreter','latex')
ylabel('$u_\mathrm{rip}/(c_\mathrm{rip}\mathcal{U}_\mathrm{mod})$ []','interpreter','latex')
set(ax,'xlim',[0 20], 'ylim',[0 1.4],'ticklabelinterpreter','latex','fontsize',15)
% $$$ plot(15,0.3,'ok','markersize',6), text(16,0.3,sprintf('$H_s=%1.1f$ m',possible_heights(1)),'interpreter','latex','fontsize',8)
% $$$ plot(15,0.4,'ok','markersiZe',8), text(16,0.4,sprintf('$H_s=%1.1f$ m',possible_heights(2)),'interpreter','latex','fontsize',8)
% $$$ plot(15,0.5,'ok','markersize',10),text(16,0.5,sprintf('$H_s=%1.1f$ m',possible_heights(3)),'interpreter','latex','fontsize',8)

legend(p0,{'Barred 100-m','Barred 50-m','Terraced 50-m'},'interpreter','latex','fontsize',10,'location','southeast')

colormap(cm_height)
M = length(possible_heights);
cb = colorbar; caxis([0 M])
ylabel(cb,'$H_s$ [m]','interpreter','latex')
pos = get(ax,'Position');
set(cb,'ylim',[0 M],'ytick',(1:M)-0.5,'yticklabel',num2str(possible_heights'),'tickdir','out','ticklabelinterpreter','latex','fontsize',10)
cb.Position(4) = 0.5*cb.Position(4);
ax.Position = pos;

figname = [figDIR,filesep,'Umax_total_divided_by_Uscale_MOD.pdf']
exportgraphics(fig2,figname)


figure(fig3)
ax = gca;
p0 = plot(-999,-999,'ok',-999,-999,'dk',-999,-999,'sk');
grid on
xlabel('$\sigma_\theta$','interpreter','latex')
ylabel('$u_\mathrm{rip}/\mathcal{U}$ []','interpreter','latex')
set(ax,'xlim',[0 20], 'ylim',[0 1.4],'ticklabelinterpreter','latex','fontsize',15)
% $$$ plot(15,0.3,'ok','markersize',6), text(16,0.3,sprintf('$H_s=%1.1f$ m',possible_heights(1)),'interpreter','latex','fontsize',8)
% $$$ plot(15,0.4,'ok','markersiZe',8), text(16,0.4,sprintf('$H_s=%1.1f$ m',possible_heights(2)),'interpreter','latex','fontsize',8)
% $$$ plot(15,0.5,'ok','markersize',10),text(16,0.5,sprintf('$H_s=%1.1f$ m',possible_heights(3)),'interpreter','latex','fontsize',8)

legend(p0,{'Barred 100-m','Barred 50-m','Terraced 50-m'},'interpreter','latex','fontsize',10,'location','southeast')

colormap(cm_height)
cb = colorbar; caxis([0 M])
pos = get(ax,'Position');
ylabel(cb,'$H_s$ [m]','interpreter','latex')
set(cb,'ylim',[0 M],'ytick',(1:M)-0.5,'yticklabel',num2str(possible_heights'),'tickdir','out','ticklabelinterpreter','latex','fontsize',10)
cb.Position(4) = 0.5*cb.Position(4);
ax.Position = pos;

% figname = [figDIR,filesep,'Umax_total_divided_by_Uscale_EST_no_coeff.pdf']
figname = [figDIR,filesep,'Umax_total_divided_by_Uscale_EST.pdf']
exportgraphics(fig3,figname)



figure(fig4)
ax = gca;
hold on,
plot([0 1.5], [0 1.5],'--k')
p0 = plot(-999,-999,'ok',-999,-999,'dk',-999,-999,'sk');
axis equal
grid on
xlabel('$\mathcal{U}$ [m/s]','interpreter','latex')
ylabel('$\mathcal{U}_\mathrm{mod}$ [m/s]','interpreter','latex')
set(ax,'xlim',[0 1.5], 'ylim',[0 1.5],'ticklabelinterpreter','latex','fontsize',15)
plot(1.18,0.4,'ok','markersize',6), text(1.22,0.4,sprintf('$H_s=%1.1f$ m',possible_heights(1)),'interpreter','latex','fontsize',8)
plot(1.18,0.5,'ok','markersiZe',8), text(1.22,0.5,sprintf('$H_s=%1.1f$ m',possible_heights(2)),'interpreter','latex','fontsize',8)
plot(1.18,0.6,'ok','markersize',10),text(1.22,0.6,sprintf('$H_s=%1.1f$ m',possible_heights(3)),'interpreter','latex','fontsize',8)

legend(p0,{'Barred 100-m','Barred 50-m','Terraced 50-m'},'interpreter','latex','fontsize',10,'location','southeast')

colormap(cm)
cb = colorbar; caxis([0 N])
ylabel(cb,'$\sigma_\theta$','interpreter','latex')
pos = get(ax,'Position');
set(cb,'ylim',[0 N],'ytick',(1:N)-0.5,'yticklabel',num2str(possible_spreads'),'tickdir','out','ticklabelinterpreter','latex','fontsize',12)
cb.Position(4) = 0.5*cb.Position(4);
ax.Position = pos;

figname = [figDIR,filesep,'Umod_vs_Uest_all.pdf']
exportgraphics(fig4,figname)





figure(fig5)
ax = gca;
p0 = plot(-999,-999,'ok',-999,-999,'dk',-999,-999,'sk');
grid on
xlabel('$\sigma_\theta$','interpreter','latex')
ylabel('$U_\mathrm{ex}/(c_\mathrm{ex}\mathcal{U})$ []','interpreter','latex')
%ylabel('$U_\mathrm{ex}$ [m/s]','interpreter','latex')
set(ax,'xlim',[0 20], 'ylim',[0 2.5],'ticklabelinterpreter','latex','fontsize',15)
% $$$ plot(15,0.3,'ok','markersize',6), text(16,0.3,sprintf('$H_s=%1.1f$ m',possible_heights(1)),'interpreter','latex','fontsize',8)
% $$$ plot(15,0.4,'ok','markersiZe',8), text(16,0.4,sprintf('$H_s=%1.1f$ m',possible_heights(2)),'interpreter','latex','fontsize',8)
% $$$ plot(15,0.5,'ok','markersize',10),text(16,0.5,sprintf('$H_s=%1.1f$ m',possible_heights(3)),'interpreter','latex','fontsize',8)

legend(p0,{'Barred 100-m','Barred 50-m','Terraced 50-m'},'interpreter','latex','fontsize',10,'location','southeast')

colormap(cm_height)
cb = colorbar; caxis([0 M])
pos = get(ax,'Position');
ylabel(cb,'$H_s$ [m]','interpreter','latex')
set(cb,'ylim',[0 M],'ytick',(1:M)-0.5,'yticklabel',num2str(possible_heights'),'tickdir','out','ticklabelinterpreter','latex','fontsize',12)
cb.Position(4) = 0.5*cb.Position(4);
ax.Position = pos;

figname = [figDIR,filesep,'Uex_total_divided_by_Uscale_vs_spread.pdf']
% figname = [figDIR,filesep,'Uex_total_vs_spread.pdf']
exportgraphics(fig5,figname)



figure(fig6)
ax = gca;
p0 = plot(-999,-999,'ok',-999,-999,'dk',-999,-999,'sk');
grid on
xlabel('$\sigma_\theta$','interpreter','latex')
ylabel('$\mathrm{rms}(u)/c_\mathrm{rms}\mathcal{U}$ []','interpreter','latex')
%ylabel('rms$(u)$ [m/s]','interpreter','latex')
set(ax,'xlim',[0 20], 'ylim',[0 1.5],'ticklabelinterpreter','latex','fontsize',15)
% $$$ plot(15,0.25,'ok','markersize',6), text(16,0.25,sprintf('$H_s=%1.1f$ m',possible_heights(1)),'interpreter','latex','fontsize',8)
% $$$ plot(15,0.3,'ok','markersiZe',8), text(16,0.3,sprintf('$H_s=%1.1f$ m',possible_heights(2)),'interpreter','latex','fontsize',8)
% $$$ plot(15,0.35,'ok','markersize',10),text(16,0.35,sprintf('$H_s=%1.1f$ m',possible_heights(3)),'interpreter','latex','fontsize',8)

legend(p0,{'Barred 100-m','Barred 50-m','Terraced 50-m'},'interpreter','latex','fontsize',10,'location','southeast')

colormap(cm_height)
cb = colorbar; caxis([0 M])
pos = get(ax,'Position');
ylabel(cb,'$H_s$ [m]','interpreter','latex')
set(cb,'ylim',[0 M],'ytick',(1:M)-0.5,'yticklabel',num2str(possible_heights'),'tickdir','out','ticklabelinterpreter','latex','fontsize',12)
cb.Position(4) = 0.5*cb.Position(4);
ax.Position = pos;

% figname = [figDIR,filesep,'Urms_total_vs_spread.pdf']
figname = [figDIR,filesep,'Urms_total_divided_by_Uscale_vs_spread.pdf']
exportgraphics(fig6,figname)

disp('c_EST:')
disp(C_EST)
disp('c_MOD:')
disp(C_MOD)
disp('C_EST_RMS')
C_EST_RMS
disp('C_EST_EX')
C_EST_EX
