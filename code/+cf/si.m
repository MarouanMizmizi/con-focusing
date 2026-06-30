function y = si(z)
% =========================================================================
%  cf.SI  Sine integral Si(z) = \int_0^z sin(t)/t dt, by quadrature.
%
%  Vectorized over z; base MATLAB only (no toolbox). The integrand has a
%  removable singularity at t = 0 (patched to 1). Used by the focusing
%  closed form cf.GAIN_FOCUS.
%
%  Author:  Marouan Mizmizi
%  E-mail:  marouan.mizmizi(at)polimi.it
%  Date:    2026-06-25
%  Version: 0
% =========================================================================

    y = arrayfun(@one, z);
end

function s = one(z)
    if z == 0; s = 0; return; end
    s = integral(@kern, 0, z, 'RelTol', 1e-10, 'AbsTol', 1e-12);
end

function v = kern(t)
    v = ones(size(t));
    nz = t ~= 0;
    v(nz) = sin(t(nz)) ./ t(nz);
end
