function w = beam_focus(coords, r, lambda, sgn)
% =========================================================================
%  cf.BEAM_FOCUS  Unit-modulus weights focused at an axial depth r.
%
%  w = cf.BEAM_FOCUS(coords, r, lambda, sgn) returns the analog beamformer
%  that conjugates the spherical phase toward an axial point at depth |r|:
%
%       w_n = exp(sgn*1j*k*sqrt(r^2 + coords_n^2)) / sqrt(numel(coords)),
%
%  with coords the array's along-axis element coordinates and k = 2*pi/lambda.
%  sgn = +1 builds a transmit atom (converging beam); sgn = -1 a receive atom
%  (so that wr' applies the matching +phase). r = Inf gives the flat (steering)
%  ramp at boresight. This atom builder is reused for focusing, con-focusing,
%  and its external (virtual-focus) branch.
%
%  Author:  Marouan Mizmizi
%  E-mail:  marouan.mizmizi(at)polimi.it
%  Date:    2026-06-25
%  Version: 0
% =========================================================================

    if nargin < 4 || isempty(sgn); sgn = 1; end
    n = numel(coords);
    if isinf(r)
        w = ones(n, 1) / sqrt(n);                     % far-field: flat phase
        return;
    end
    k = 2*pi/lambda;
    w = exp(sgn * 1j * k * sqrt(r^2 + coords(:).^2)) / sqrt(n);
end
