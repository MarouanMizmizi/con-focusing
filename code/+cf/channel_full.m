function H = channel_full(pt, pr, lambda)
% =========================================================================
%  cf.CHANNEL_FULL  Exact line-of-sight spherical channel (no approximation).
%
%  H = cf.CHANNEL_FULL(pt, pr, lambda) returns the M x N channel between a
%  transmit array of N elements at positions pt (N x 3) and a receive array
%  of M elements at positions pr (M x 3), at wavelength lambda:
%
%       H(m,n) = exp(-1j*k*|pr_m - pt_n|),   k = 2*pi/lambda,
%
%  using the TRUE element-pair Euclidean distances (full spherical wavefront,
%  no Fresnel/paraxial expansion). This is the single channel generator reused
%  by every campaign that needs the exact channel.
%
%  Author:  Marouan Mizmizi
%  E-mail:  marouan.mizmizi(at)polimi.it
%  Date:    2026-06-25
%  Version: 0
% =========================================================================

    k  = 2*pi/lambda;
    dx = pr(:,1) - pt(:,1).';                          % M x N
    dy = pr(:,2) - pt(:,2).';
    dz = pr(:,3) - pt(:,3).';
    H  = exp(-1j * k * sqrt(dx.^2 + dy.^2 + dz.^2));
end
