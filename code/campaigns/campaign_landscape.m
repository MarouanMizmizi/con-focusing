function campaign_landscape(cfg)
% =========================================================================
%  CAMPAIGN_LANDSCAPE  Figure 9: gain over the curvature plane (3 panels).
%
%  10*log10(N_F*G) over (q_t, q_r) = (D/r_t, D/r_r) at N_F = cfg.landscape.NF,
%  for each rho in cfg.landscape.rho_list (one open figure per rho). The
%  confocal ridge (q_t-1)(q_r-1)=1 is the same for every rho; focusing (1,1)
%  is a trough, steering (0,0) lies on the ridge, and the two con-focal centres
%  P_+ = (1+rho,(1+rho)/rho), P_- = (1-rho,-(1-rho)/rho) are the optima.
%
%  Reuses: cf.FIELD_GRID, cf.DIVMAP.
%
%  Author:  Marouan Mizmizi
%  E-mail:  marouan.mizmizi(at)polimi.it
%  Date:    2026-06-25
%  Version: 0
% =========================================================================

    p    = cfg.landscape;
    NF   = p.NF;
    q    = linspace(p.q_range(1), p.q_range(2), p.n_q);
    name = {'fig03_landscape_a', 'fig03_landscape_b', 'fig03_landscape_c'};

    for k = 1:numel(p.rho_list)
        rho = p.rho_list(k);
        At  = pi*(NF/rho)*(q - 1);                     % N_t = N_F/rho
        Br  = pi*(NF*rho)*(q - 1);                     % N_r = N_F*rho
        GdB = 10*log10(max(NF * cf.field_grid(At, Br, NF), 1e-12));

        [fig, ax] = cf.figure_new(cfg);
        imagesc(ax, q, q, GdB.');  set(ax, 'YDir', 'normal');
        colormap(ax, cf.divmap(cfg));  clim(ax, [-30 0]);  axis(ax, 'image');

        for qt = {linspace(q(1), 0.999, 400), linspace(1.001, q(end), 400)}
            qr = 1 + 1 ./ (qt{1} - 1);  m = qr >= q(1) & qr <= q(end);
            plot(ax, qt{1}(m), qr(m), 'w--', 'LineWidth', 0.9);
        end
        plot(ax, 0, 0, 'w*', 'MarkerSize', 8, 'LineWidth', 1.0);
        plot(ax, 1, 1, 'o', 'Color', cfg.style.col.ff, 'MarkerFaceColor', cfg.style.col.ff, 'MarkerEdgeColor', 'k', 'MarkerSize', 5);
        plot(ax, 1+rho,  (1+rho)/rho,  '^', 'Color', cfg.style.col.cc, 'MarkerFaceColor', cfg.style.col.cc, 'MarkerEdgeColor', 'k', 'MarkerSize', 6);
        plot(ax, 1-rho, -(1-rho)/rho,  'v', 'Color', cfg.style.col.cc, 'MarkerFaceColor', cfg.style.col.cc, 'MarkerEdgeColor', 'k', 'MarkerSize', 6);
        xlim(ax, [q(1) q(end)]);  ylim(ax, [q(1) q(end)]);
        xticks(ax, -10:5:10);  yticks(ax, -10:5:10);
        xlabel(ax, '$q_{\mathrm{t}}$', 'FontSize', cfg.style.fs_label);
        ylabel(ax, '$q_{\mathrm{r}}$', 'FontSize', cfg.style.fs_label);
        cb = colorbar(ax);  cb.TickLabelInterpreter = 'latex';  set(cb, 'FontSize', cfg.style.fs_tick);
        cb.Label.Interpreter = 'latex';  cb.Label.String = '$N_{\mathrm{F}}\,G$ [dB]';  cb.Label.FontSize = cfg.style.fs_label;

        cfg.save_raster = true;
        if k <= numel(name); cf.figure_finish(fig, name{k}, cfg); end
    end
end
