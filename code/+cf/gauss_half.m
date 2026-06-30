function [x, w] = gauss_half(n)
% =========================================================================
%  cf.GAUSS_HALF  n-point Gauss-Legendre nodes/weights on [-1/2, 1/2].
%
%  [x, w] = cf.GAUSS_HALF(n) returns row vectors x, w with sum(w) = 1, by the
%  Golub-Welsch eigenvalue method (base MATLAB only). Used by the field-integral
%  kernel cf.FIELD_GRID.
%
%  Author:  Marouan Mizmizi
%  E-mail:  marouan.mizmizi(at)polimi.it
%  Date:    2026-06-25
%  Version: 0
% =========================================================================

    i = 1:n-1;
    b = i ./ sqrt(4*i.^2 - 1);
    J = diag(b, 1) + diag(b, -1);
    [V, D] = eig(J);
    [x, idx] = sort(diag(D));
    w = 2 * V(1, idx).^2;
    x = x(:).' / 2;                                   % [-1,1] -> [-1/2,1/2]
    w = w(:).' / 2;                                   % weights sum 2 -> 1
end
