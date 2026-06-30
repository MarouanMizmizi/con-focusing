function [fig, ax] = figure_new(cfg)
% =========================================================================
%  cf.FIGURE_NEW  Open a paper-styled figure/axes pair (left OPEN, not saved).
%
%  [fig, ax] = cf.FIGURE_NEW(cfg) returns a white figure at the fixed canvas
%  size cfg.style.w x cfg.style.h with box on, grid off, LaTeX ticks. The
%  figure is intentionally NOT closed and NOT saved here: every campaign
%  leaves its figures open on screen (cf.FIGURE_FINISH saves only on request).
%
%  Author:  Marouan Mizmizi
%  E-mail:  marouan.mizmizi(at)polimi.it
%  Date:    2026-06-25
%  Version: 0
% =========================================================================

    st = cfg.style;
    fig = figure('Units', 'inches', 'Position', [1 1 st.w st.h], ...
                 'Color', 'w', 'PaperPositionMode', 'auto');
    ax = axes(fig);
    box(ax, 'on');  grid(ax, 'off');  hold(ax, 'on');
    set(ax, 'LineWidth', st.lw_axes, 'FontSize', st.fs_tick, ...
            'TickLabelInterpreter', 'latex', 'Layer', 'top');
end
