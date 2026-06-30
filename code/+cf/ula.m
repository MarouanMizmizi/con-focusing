function p = ula(N, spacing, origin, tilt, roll)
% =========================================================================
%  cf.ULA  3-D element positions of a uniform linear array.
%
%  p = cf.ULA(N, spacing) returns an N x 3 matrix of element positions for a
%  centred ULA of N elements at the given spacing, lying along the global x
%  axis at the origin (boresight transmit array).
%
%  p = cf.ULA(N, spacing, origin, tilt, roll) places the array centre at
%  origin (1 x 3) and orients its axis by:
%     tilt  : rotation toward the link (z) axis  -> axis (cos tilt, 0, sin tilt)
%     roll  : rotation of the axis within the broadside (x,y) plane by 'roll'
%  so the unit axis is (cos tilt cos roll, cos tilt sin roll, sin tilt). With
%  origin = [0 0 D] this builds the receive array. Defaults: origin = 0,
%  tilt = 0, roll = 0 (boresight along x).
%
%  Author:  Marouan Mizmizi
%  E-mail:  marouan.mizmizi(at)polimi.it
%  Date:    2026-06-25
%  Version: 0
% =========================================================================

    if nargin < 3 || isempty(origin); origin = [0 0 0]; end
    if nargin < 4 || isempty(tilt);   tilt   = 0;       end
    if nargin < 5 || isempty(roll);   roll   = 0;       end

    s    = ((0:N-1) - (N-1)/2).' * spacing;            % N x 1 along-axis coord
    axis = [cos(tilt)*cos(roll), cos(tilt)*sin(roll), sin(tilt)];
    p    = origin + s * axis;                          % N x 3
end
