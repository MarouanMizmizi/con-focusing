function G = gain_steer(NF, rho)
% =========================================================================
%  cf.GAIN_STEER  Closed-form far-field steering POWER gain, Theorem 1(iii).
%
%       G_FF(NF,rho) = | nu_+ phi(nu_+) - nu_- phi(nu_-) |^2 / NF^2,
%       nu_pm = NF*(1 +- rho)^2 / (4 rho),
%
%  with phi = cf.PHIFUN. Vectorized over NF; rho defaults to 1 (equal
%  apertures), where G_FF = |phi(NF)|^2. Power gain; G_FF = Theta(rho/NF) in
%  the deep near field.
%
%  Author:  Marouan Mizmizi
%  E-mail:  marouan.mizmizi(at)polimi.it
%  Date:    2026-06-25
%  Version: 0
% =========================================================================

    if nargin < 2 || isempty(rho); rho = 1; end
    NF = NF(:).';
    g  = zeros(size(NF));
    for i = 1:numel(NF)
        nfi = NF(i);
        nup = nfi*(1 + rho)^2 / (4*rho);
        num = nfi*(1 - rho)^2 / (4*rho);
        g(i) = abs(nup*cf.phifun(nup) - num*cf.phifun(num)) / nfi;
    end
    G = g.^2;
end
