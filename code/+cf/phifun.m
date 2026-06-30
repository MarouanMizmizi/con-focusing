function v = phifun(nu)
% =========================================================================
%  cf.PHIFUN  Auxiliary function phi(nu) of the steering closed form (Thm 1).
%
%       phi(nu) = sqrt(2/nu)*(C - 1j*S)(sqrt(2 nu))
%                 - (1 - exp(-1j*pi*nu)) / (1j*pi*nu),
%
%  with C, S the Fresnel integrals (cf.FRESNEL convention) and phi(0+) = 1.
%  Scalar nu. Used by cf.GAIN_STEER.
%
%  Author:  Marouan Mizmizi
%  E-mail:  marouan.mizmizi(at)polimi.it
%  Date:    2026-06-25
%  Version: 0
% =========================================================================

    if nu < 1e-10
        v = 1 + 0i;  return;
    end
    z = sqrt(2*nu);
    [C, S] = cf.fresnel(z);
    v = sqrt(2/nu) * (C - 1i*S) - (1 - exp(-1i*pi*nu)) / (1i*pi*nu);
end
