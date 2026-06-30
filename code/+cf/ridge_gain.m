function G = ridge_gain(tau, NF, ngrid)
% =========================================================================
%  cf.RIDGE_GAIN  Exact on-ridge 1-D reduction of the confocal-family gain.
%
%  G = cf.RIDGE_GAIN(tau, NF) returns the normalized POWER gain on the confocal
%  ridge at footprint ratio tau,
%
%     G = | \int m(w) exp(j pi NF w^2 / tau) dw |^2,
%
%  with m(w) the overlap density of Unif(-tau/2,tau/2)*Unif(-1/2,1/2). tau = 1
%  is the equal-subtense con-focusing pair (ridge crest); tau = 1/rho is
%  steering. Scalar tau, NF. ngrid defaults to 20000.
%
%  Author:  Marouan Mizmizi
%  E-mail:  marouan.mizmizi(at)polimi.it
%  Date:    2026-06-25
%  Version: 0
% =========================================================================

    if nargin < 3 || isempty(ngrid); ngrid = 20000; end
    tau = abs(tau);
    if tau < 1e-6; G = 0; return; end
    w = linspace(-(tau+1)/2, (tau+1)/2, ngrid);
    m = max(0, min(0.5, (w+0.5)/tau) - max(-0.5, (w-0.5)/tau));
    G = abs(trapz(w, m .* exp(1i*pi*NF/tau .* w.^2)))^2;
end
