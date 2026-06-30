function campaign_blind_protocol(cfg)
% =========================================================================
%  CAMPAIGN_BLIND_PROTOCOL  Validation of the geometry-free inversion (Sec. V).
%
%  Console check (no figure): from a far-field and a focusing power measurement
%  the ratio R = G_FF/G_foc is formed and the closed-form map R(N_F,rho) is
%  inverted for N_F (hence the range D_hat). The con-focusing pair built on
%  D_hat is then evaluated on the exact channel and its residual loss vs the
%  genie (D-known) optimum is reported, per N_F.
%
%  Reuses: cf.LINK, cf.CHANNEL_FULL, cf.SCHEME_PAIR, cf.ARRAY_GAIN,
%          cf.GAIN_FOCUS, cf.GAIN_STEER.
%
%  Author:  Marouan Mizmizi
%  E-mail:  marouan.mizmizi(at)polimi.it
%  Date:    2026-06-25
%  Version: 0
% =========================================================================

    lam = cfg.lambda;  rho = cfg.blind_protocol.rho;
    ratio_th = @(nf) cf.gain_steer(nf, rho) ./ cf.gain_focus(nf);   % monotone map

    fprintf('\n== CAMPAIGN_BLIND_PROTOCOL : two-measurement range inversion ==\n');
    fprintf('   true N_F   N_F_hat   err%%    residual loss vs genie [dB]\n');
    for NF = cfg.blind_protocol.NF_list
        g = cf.link(cfg, NF, rho);
        H = cf.channel_full(g.pt, g.pr, lam);

        [wt, wr] = cf.scheme_pair('focus', g, lam);   Gfoc = cf.array_gain(H, wt, wr);
        [wt, wr] = cf.scheme_pair('steer', g, lam);   Gff  = cf.array_gain(H, wt, wr);
        R = Gff / Gfoc;

        NF_hat = fzero(@(nf) ratio_th(nf) - R, [2.5 80]);
        gH = g;  gH.D = g.Lt*g.Lr/(lam*NF_hat);        % range implied by N_F_hat
        [wt, wr] = cf.scheme_pair('confocus', gH, lam);  g_hat = cf.array_gain(H, wt, wr);
        [wt, wr] = cf.scheme_pair('confocus', g,  lam);  g_gen = cf.array_gain(H, wt, wr);

        fprintf('   %6.1f    %7.2f   %+5.1f   %8.3f\n', ...
                NF, NF_hat, 100*(NF_hat/NF-1), 10*log10(g_gen/g_hat));
    end
    fprintf('\n');
end
