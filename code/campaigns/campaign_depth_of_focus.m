function campaign_depth_of_focus(cfg)
% =========================================================================
%  CAMPAIGN_DEPTH_OF_FOCUS  Validation of the depth-of-focus law (Lemma 2).
%
%  Console check (no figure): the con-focusing pair built at an estimated range
%  D_hat = (1+eps)*D loses 3 dB at a relative ranging error eps_3dB that scales
%  as the inverse joint-aperture Fresnel number, eps ~ 4/(pi*nu_+),
%  nu_+ = (Lt+Lr)^2/(4 lambda D). Prints, per (N_F, rho), the predicted scale,
%  the measured 3-dB tolerance, and their ratio.
%
%  Reuses: cf.LINK, cf.CHANNEL_FULL, cf.SCHEME_PAIR, cf.ARRAY_GAIN.
%
%  Author:  Marouan Mizmizi
%  E-mail:  marouan.mizmizi(at)polimi.it
%  Date:    2026-06-25
%  Version: 0
% =========================================================================

    lam = cfg.lambda;
    fprintf('\n== CAMPAIGN_DEPTH_OF_FOCUS : ranging tolerance vs 4/(pi nu_+) ==\n');
    fprintf('   N_F   rho     nu_+    pred 4/(pi nu+)  meas eps_3dB   ratio\n');
    for cs = cfg.depth_of_focus.cases.'
        NF = cs(1);  rho = cs(2);
        g  = cf.link(cfg, NF, rho);
        H  = cf.channel_full(g.pt, g.pr, lam);
        nup = (g.Lt + g.Lr)^2 / (4*lam*g.D);
        eps_pred = 4/(pi*nup);

        [wt, wr] = cf.scheme_pair('confocus', g, lam);
        g0 = cf.array_gain(H, wt, wr);                 % D-known optimum

        eps_v = linspace(0, 4*eps_pred, 41);  loss = zeros(size(eps_v));
        for i = 1:numel(eps_v)
            gA = g;  gA.D = g.D*(1 + eps_v(i));        % beamformer built at D_hat
            [wt, wr] = cf.scheme_pair('confocus', gA, lam);
            loss(i) = 10*log10(g0 / cf.array_gain(H, wt, wr));
        end
        i3 = find(loss > 3, 1, 'first');
        if isempty(i3) || i3 == 1
            eps3 = NaN;
        else
            eps3 = interp1(loss(i3-1:i3), eps_v(i3-1:i3), 3);
        end
        fprintf('  %5.1f  %.3f  %7.1f   %10.4f     %9.4f    %5.2f\n', ...
                NF, g.rho, nup, eps_pred, eps3, eps3/eps_pred);
    end
    fprintf('\n');
end
