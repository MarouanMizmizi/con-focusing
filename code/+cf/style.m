function st = style()
% =========================================================================
%  cf.STYLE  Single source of truth for the figure look (colours, sizes).
%
%  st = cf.STYLE() sets the global LaTeX text interpreters and returns a
%  struct with the canvas size, font sizes, line widths, the colour-blind-safe
%  Okabe-Ito palette, and the fixed scheme -> (colour,line,marker) map. Call
%  once and pass st (or cfg.style) around. No file I/O, no figure is created.
%
%  Author:  Marouan Mizmizi
%  E-mail:  marouan.mizmizi(at)polimi.it
%  Date:    2026-06-25
%  Version: 0
% =========================================================================

    set(groot, 'defaultTextInterpreter',          'latex', ...
               'defaultAxesTickLabelInterpreter', 'latex', ...
               'defaultLegendInterpreter',        'latex');

    % canvas and typography (single-column TWC figure, generated at final size)
    st.w = 3.5;  st.h = 2.4;                       % inches (export == include)
    st.fs_label = 9;  st.fs_tick = 8;  st.fs_legend = 7.5;  st.fs_annot = 8;
    st.lw = 1.1;  st.lw_axes = 0.6;  st.ms = 3.6;

    % Okabe-Ito colour-blind-safe palette, one fixed colour per scheme
    hex = @(s) sscanf(s(2:end), '%2x%2x%2x', [1 3]) / 255;
    st.col.foc = hex('#0072B2');                   % focusing      (blue)
    st.col.ff  = hex('#D55E00');                   % steering      (vermillion)
    st.col.eig = [0 0 0];                          % eigenbound    (black)
    st.col.cc  = hex('#009E73');                   % con-focusing  (green)
    st.col.pp  = hex('#CC79A7');                   % aux           (purple)

    % fixed scheme -> (colour, line style, marker) map
    st.sty.foc = struct('c', st.col.foc, 'ls', '-',  'm', 'o');
    st.sty.ff  = struct('c', st.col.ff,  'ls', '--', 'm', 's');
    st.sty.eig = struct('c', st.col.eig, 'ls', ':',  'm', 'd');
    st.sty.cc  = struct('c', st.col.cc,  'ls', '-.', 'm', '^');
    st.sty.pp  = struct('c', st.col.pp,  'ls', '-',  'm', 'v');
end
