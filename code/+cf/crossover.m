function NFs = crossover(rho)
% =========================================================================
%  cf.CROSSOVER  Focusing/steering crossover N_F^*(rho).
%
%  NFs = cf.CROSSOVER()    returns the rho = 1 value, N_F^* = 1.947...
%  NFs = cf.CROSSOVER(rho) returns the first sign change of G_foc - G_FF for a
%        given rho (NaN if none on the search grid). Base-MATLAB fzero.
%
%  Author:  Marouan Mizmizi
%  E-mail:  marouan.mizmizi(at)polimi.it
%  Date:    2026-06-25
%  Version: 0
% =========================================================================

    if nargin < 1 || isempty(rho); rho = 1; end
    f = @(x) cf.gain_focus(x) - cf.gain_steer(x, rho);
    if abs(rho - 1) < 1e-12
        NFs = fzero(f, [1 3]);  return;
    end
    grid = logspace(log10(0.1), log10(80), 1500);
    d    = arrayfun(f, grid);
    k    = find(d(1:end-1) .* d(2:end) < 0, 1, 'first');
    if isempty(k); NFs = NaN; return; end
    NFs = fzero(f, [grid(k) grid(k+1)]);
end
