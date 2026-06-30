function [wt, wr] = scheme_pair(scheme, geom, lambda)
% =========================================================================
%  cf.SCHEME_PAIR  Transmit/receive weights for a named beamforming scheme.
%
%  [wt, wr] = cf.SCHEME_PAIR(scheme, geom, lambda) returns the unit-modulus
%  pair for one of the reference schemes of the paper, on the geometry geom
%  (from cf.LINK). Centralizes the focal-depth logic so every campaign builds
%  the same atoms via cf.BEAM_FOCUS:
%
%     'focus'        focus on the user: r_t = r_r = D       (curvatures 0,0)
%     'steer'        far-field flat phase ramp              (on the ridge)
%     'confocus'     internal con-focal point P_+: r_t = D/(1+rho),
%                    r_r = rho*D/(1+rho)                    (the optimum)
%     'confocus_ext' external con-focal point P_-: virtual focus beyond the
%                    RX at D/(1-rho); equals 'steer' when rho = 1
%
%  Author:  Marouan Mizmizi
%  E-mail:  marouan.mizmizi(at)polimi.it
%  Date:    2026-06-25
%  Version: 0
% =========================================================================

    x = geom.x;  y = geom.y;  D = geom.D;  rho = geom.rho;

    switch lower(scheme)
        case 'focus'
            wt = cf.beam_focus(x, D, lambda, +1);
            wr = cf.beam_focus(y, D, lambda, -1);

        case 'steer'
            wt = cf.beam_focus(x, Inf, lambda, +1);
            wr = cf.beam_focus(y, Inf, lambda, -1);

        case 'confocus'                               % internal centre P_+
            rt = D/(1+rho);  rr = rho*D/(1+rho);
            wt = cf.beam_focus(x, rt, lambda, +1);
            wr = cf.beam_focus(y, rr, lambda, -1);

        case 'confocus_ext'                           % external centre P_-
            if rho > 1 - 1e-9
                [wt, wr] = cf.scheme_pair('steer', geom, lambda);   % degenerates to steering
                return;
            end
            zf = D/(1-rho);                            % virtual focus beyond RX
            wt = cf.beam_focus(x, zf,   lambda, +1);
            wr = cf.beam_focus(y, zf-D, lambda, +1);   % RX wavefront diverges: +phase

        otherwise
            error('cf:scheme_pair', 'unknown scheme "%s"', scheme);
    end
end
