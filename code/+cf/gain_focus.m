function G = gain_focus(NF)
% =========================================================================
%  cf.GAIN_FOCUS  Closed-form focusing POWER gain, Theorem 1(i).
%
%       G_foc(NF) = [ (2/(pi*NF)) * Si(pi*NF/2) ]^2.
%
%  Vectorized over NF; G -> 1 as NF -> 0, and G = Theta(1/NF^2) in the deep
%  near field. Power gain (square of the field modulus).
%
%  Author:  Marouan Mizmizi
%  E-mail:  marouan.mizmizi(at)polimi.it
%  Date:    2026-06-25
%  Version: 0
% =========================================================================

    NF = NF(:).';
    g  = ones(size(NF));
    nz = NF > 1e-12;
    g(nz) = 2 ./ (pi*NF(nz)) .* cf.si(pi*NF(nz)/2);
    G = g.^2;
end
