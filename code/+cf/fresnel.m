function [C, S] = fresnel(z)
% =========================================================================
%  cf.FRESNEL  Fresnel integrals (paper convention), by quadrature.
%
%  [C, S] = cf.FRESNEL(z) returns
%       C(z) = \int_0^z cos(pi t^2/2) dt,
%       S(z) = \int_0^z sin(pi t^2/2) dt,
%  the convention used in Theorem 1 and cf.PHIFUN. Vectorized over z; base
%  MATLAB only (no toolbox).
%
%  Author:  Marouan Mizmizi
%  E-mail:  marouan.mizmizi(at)polimi.it
%  Date:    2026-06-25
%  Version: 0
% =========================================================================

    C = arrayfun(@(zz) integral(@(t) cos(pi*t.^2/2), 0, zz, 'RelTol', 1e-10), z);
    S = arrayfun(@(zz) integral(@(t) sin(pi*t.^2/2), 0, zz, 'RelTol', 1e-10), z);
end
