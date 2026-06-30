function campaign_crossover_map(cfg)
% =========================================================================
%  CAMPAIGN_CROSSOVER_MAP  Figure 8: steering/focusing gain-ratio map.
%
%  Heatmap of 10*log10(G_FF/G_foc) over the (N_F, rho) plane. Vermillion where
%  steering wins, blue where focusing wins; the heavy 0 dB contour is the
%  crossover separatrix N_F^*(rho). Closed forms only (no channel build).
%
%  Reuses: cf.GAIN_FOCUS, cf.GAIN_STEER, cf.DIVMAP, cf.FIGURE_NEW.
%
%  Author:  Marouan Mizmizi
%  E-mail:  marouan.mizmizi(at)polimi.it
%  Date:    2026-06-25
%  Version: 0
% =========================================================================

    p   = cfg.crossover_map;
    NF  = linspace(p.NF_range(1), p.NF_range(2), p.n_NF);
    rho = linspace(p.rho_range(1), p.rho_range(2), p.n_rho);
    Lmax = p.clip_dB;

    Pfoc = cf.gain_focus(NF);                          % rho-independent row
    R = zeros(numel(rho), numel(NF));
    for j = 1:numel(rho)
        R(j,:) = 10*log10(cf.gain_steer(NF, rho(j)) ./ Pfoc);
    end
    Rc = max(min(R, Lmax), -Lmax);

    [fig, ax] = cf.figure_new(cfg);
    imagesc(ax, NF, rho, Rc);  set(ax, 'YDir', 'normal');  hold(ax, 'on');
    colormap(ax, cf.divmap(cfg, 255));  clim(ax, [-Lmax Lmax]);

    [C, h] = contour(ax, NF, rho, R, [-10 -6 -3 3 6 10], 'LineColor', [0.15 0.15 0.15], 'LineWidth', 0.5);
    clabel(C, h, 'FontSize', cfg.style.fs_annot-1.5, 'Color', [0.15 0.15 0.15], 'LabelSpacing', 350);
    contour(ax, NF, rho, R, [0 0], 'LineColor', [0 0 0], 'LineWidth', cfg.style.lw);

    xlim(ax, [0 p.NF_range(2)]);  ylim(ax, [0 1]);
    xlabel(ax, '$N_{\mathrm{F}}$', 'FontSize', cfg.style.fs_label);
    ylabel(ax, '$\rho = L_{\mathrm{r}}/L_{\mathrm{t}}$', 'FontSize', cfg.style.fs_label);
    cb = colorbar(ax);  cb.Label.Interpreter = 'latex';
    cb.Label.String = '$10\log_{10}(G_{\mathrm{FF}}/G_{\mathrm{foc}})$ [dB]';
    cb.Label.FontSize = cfg.style.fs_label;  cb.FontSize = cfg.style.fs_tick;

    cfg.save_raster = true;                            % heatmap: raster export
    cf.figure_finish(fig, 'fig02_boundary_map', cfg);
end
