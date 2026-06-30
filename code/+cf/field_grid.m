function G = field_grid(Avec, Bvec, NF, n)
% =========================================================================
%  cf.FIELD_GRID  Continuous-aperture POWER gain over a grid of curvatures.
%
%  G = cf.FIELD_GRID(Avec, Bvec, NF, n) returns the |Avec| x |Bvec| matrix of
%  normalized POWER gains
%
%     G(p,q) = | \iint_{[-1/2,1/2]^2} exp(j(A_p u^2 + B_q v^2 + 2 pi NF u v))
%               du dv |^2,
%
%  by n-point Gauss-Legendre quadrature (cf.GAUSS_HALF). This is the field
%  integral of the focused-pair family in curvature coordinates (A,B); the
%  named schemes are particular (A,B) points. n defaults to 512.
%
%  Author:  Marouan Mizmizi
%  E-mail:  marouan.mizmizi(at)polimi.it
%  Date:    2026-06-25
%  Version: 0
% =========================================================================

    if nargin < 4 || isempty(n); n = 512; end
    [u, w] = cf.gauss_half(n);
    K = exp(1i*2*pi*NF*(u.'*u)) .* w;                 % n x n (weight on v cols)
    inner = zeros(numel(Bvec), numel(u));
    for j = 1:numel(Bvec)
        inner(j, :) = (K * exp(1i*Bvec(j)*u.^2).').';
    end
    EA = exp(1i*(Avec(:)*u.^2)) .* w;                 % nA x n
    G  = abs(EA * inner.').^2;                         % nA x nB, POWER
end
