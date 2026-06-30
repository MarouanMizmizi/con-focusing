function figure_finish(fig, name, cfg)
% =========================================================================
%  cf.FIGURE_FINISH  Optionally save a figure; never close it.
%
%  cf.FIGURE_FINISH(fig, name, cfg) saves FIG to cfg.fig_dir/name.(pdf,png)
%  ONLY when cfg.save_figures is true; by default it does nothing so the
%  figure stays open on screen. Vector PDF for line plots, raster PDF for
%  heatmaps (pass cfg.save_raster=true via the caller's cfg copy).
%
%  Author:  Marouan Mizmizi
%  E-mail:  marouan.mizmizi(at)polimi.it
%  Date:    2026-06-25
%  Version: 0
% =========================================================================

    if ~isfield(cfg, 'save_figures') || ~cfg.save_figures
        return;                                   % default: keep open, do not save
    end
    if ~exist(cfg.fig_dir, 'dir'); mkdir(cfg.fig_dir); end

    raster = isfield(cfg, 'save_raster') && cfg.save_raster;
    pdf = fullfile(cfg.fig_dir, [name '.pdf']);
    png = fullfile(cfg.fig_dir, [name '.png']);
    if raster
        exportgraphics(fig, pdf, 'ContentType', 'image', 'Resolution', 600);
    else
        exportgraphics(fig, pdf, 'ContentType', 'vector');
    end
    exportgraphics(fig, png, 'Resolution', 220);
    fprintf('   saved %s.pdf\n', name);
end
