function cmap = divmap(cfg, n)
% =========================================================================
%  cf.DIVMAP  Shared diverging colormap (focusing-blue -> white -> steering).
%
%  cmap = cf.DIVMAP(cfg, n) returns an n-colour diverging map from the
%  focusing colour through white to the steering colour, centred at the
%  midpoint. Used by the (N_F,rho) ratio map and the curvature landscapes so
%  the heatmaps share one colourbar style.
%
%  Author:  Marouan Mizmizi
%  E-mail:  marouan.mizmizi(at)polimi.it
%  Date:    2026-06-25
%  Version: 0
% =========================================================================

    if nargin < 2 || isempty(n); n = 255; end
    cNeg = cfg.style.col.foc;  cPos = cfg.style.col.ff;  w = [1 1 1];
    if mod(n, 2) == 0; n = n + 1; end
    m  = (n + 1) / 2;
    lo = [linspace(cNeg(1), w(1), m).', linspace(cNeg(2), w(2), m).', linspace(cNeg(3), w(3), m).'];
    hi = [linspace(w(1), cPos(1), m).', linspace(w(2), cPos(2), m).', linspace(w(3), cPos(3), m).'];
    cmap = [lo; hi(2:end, :)];
end
