function campaign_offboresight(cfg)
% =========================================================================
%  CAMPAIGN_OFFBORESIGHT  Validation of the off-boresight covariance (Cor. 2).
%
%  Console check (no figure): for several tilt pairs (theta_t, theta_r) with
%  zero roll, the exact-channel focusing and steering gains collapse onto the
%  boresight closed forms evaluated at the EFFECTIVE parameters
%       N_F^eff = N_F*cos(theta_t)*cos(theta_r),
%       rho_eff = (Lr*cos theta_r)/(Lt*cos theta_t).
%  Prints, per tilt pair, the relative error between exact gains and theory.
%
%  Reuses: cf.ULA, cf.CHANNEL_FULL, cf.GAIN_FOCUS, cf.GAIN_STEER.
%
%  Author:  Marouan Mizmizi
%  E-mail:  marouan.mizmizi(at)polimi.it
%  Date:    2026-06-25
%  Version: 0
% =========================================================================

    lam = cfg.lambda;  d = cfg.spacing;  N = cfg.N;  M = N;   % equal apertures
    Lt = (N-1)*d;  Lr = (M-1)*d;
    NFeff = cfg.offboresight.NF_eff;

    fprintf('\n== CAMPAIGN_OFFBORESIGHT : coplanar covariance (roll phi = 0) ==\n');
    for tp = cfg.offboresight.tilts_deg.'
        tt = deg2rad(tp(1));  tr = deg2rad(tp(2));
        ct = cos(tt);  cr = cos(tr);
        rho_eff = min((Lr*cr)/(Lt*ct), (Lt*ct)/(Lr*cr));
        fprintf('\n theta_t=%2d  theta_r=%2d   rho_eff=%.3f\n', tp(1), tp(2), rho_eff);
        fprintf('   N_F^eff   g_foc(sim)  g_foc(th)  relerr   g_ff(sim)  g_ff(th)   relerr\n');
        for nfe = NFeff
            D = Lt*Lr*ct*cr/(lam*nfe);                 % distance realizing N_F^eff
            [gf, gF] = gains_tilt(cfg, D, tt, tr);
            gf_th = sqrt(cf.gain_focus(nfe));
            gF_th = sqrt(cf.gain_steer(nfe, rho_eff));
            fprintf('   %7.4f   %.5f     %.5f    %6.1e  %.5f    %.5f    %6.1e\n', ...
                    nfe, gf, gf_th, abs(gf-gf_th)/gf_th, gF, gF_th, abs(gF-gF_th)/gF_th);
        end
    end
    fprintf('\n');
end

% ---- exact-channel focusing/steering field gains for tilted ULAs (phi = 0) ----
function [g_foc, g_ff] = gains_tilt(cfg, D, tt, tr)
    lam = cfg.lambda;  d = cfg.spacing;  N = cfg.N;  M = N;  k = 2*pi/lam;
    pt = cf.ula(N, d, [0 0 0], tt, 0);                 % tilted TX
    pr = cf.ula(M, d, [0 0 D], tr, 0);                 % tilted RX (coplanar)
    H  = cf.channel_full(pt, pr, lam);
    x  = ((0:N-1) - (N-1)/2).' * d;  y = ((0:M-1) - (M-1)/2).' * d;

    % phase-centre focusing on the opposite array centre
    dt_c = vecnorm(pt - [0 0 D], 2, 2);  dr_c = vecnorm(pr - [0 0 0], 2, 2);
    wt = exp( 1i*k*dt_c)/sqrt(N);  wr = exp(-1i*k*dr_c)/sqrt(M);
    g_foc = abs(wr' * H * wt)/sqrt(N*M);

    % far-field steering: conjugate the longitudinal (linear) term
    wtf = exp(-1i*k*x*sin(tt))/sqrt(N);  wrf = exp(-1i*k*y*sin(tr))/sqrt(M);
    g_ff = abs(wrf' * H * wtf)/sqrt(N*M);
end
