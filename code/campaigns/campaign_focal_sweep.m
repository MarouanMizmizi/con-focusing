function campaign_focal_sweep(cfg)
% =========================================================================
%  CAMPAIGN_FOCAL_SWEEP  Figure 5: gain along the con-focusing family.
%
%  Power gain (dB) vs the TX curvature x = D/r_t, with the RX co-focused on the
%  same axial point, at rho = cfg.focal_sweep.rho and N_F = cfg.focal_sweep.NF.
%  The two similitude centres P_-/P_+ (x = 1∓rho) are the peaks riding the
%  eigenbound; the user (x = 1) is the valley; steering is x = 0. Line: exact
%  on-ridge 1-D reduction; dashed: crest envelope; markers: exact channel.
%
%  Reuses: cf.LINK, cf.CHANNEL_FULL, cf.ARRAY_GAIN, cf.BEAM_FOCUS, cf.RIDGE_GAIN.
%
%  Author:  Marouan Mizmizi
%  E-mail:  marouan.mizmizi(at)polimi.it
%  Date:    2026-06-25
%  Version: 0
% =========================================================================

    p   = cfg.focal_sweep;
    lam = cfg.lambda;
    g   = cf.link(cfg, p.NF, p.rho);                   % geometry (rho ~ 1/3)
    rho = g.rho;  NF = p.NF;  D = g.D;
    H   = cf.channel_full(g.pt, g.pr, lam);
    dB  = @(v) 10*log10(max(v, 1e-12));
    s   = cfg.style.sty;

    xs  = linspace(0, 2, 801);
    Gl  = arrayfun(@(x) cf.ridge_gain((x-1)/rho, NF), xs);     % exact 1-D reduction
    env = arrayfun(@(x) crest(x, rho, NF), xs);               % crest envelope
    xm  = linspace(0, 2, 41);  xm = xm(abs(xm-1) > 1e-3 & xm > 1e-6);
    Gm  = arrayfun(@(x) cofocus_gain(x, g, H, lam), xm);      % exact channel

    [fig, ax] = cf.figure_new(cfg);
    plot(ax, xs, dB(Gl),  '-',  'Color', s.cc.c, 'LineWidth', cfg.style.lw);
    plot(ax, xs, dB(env), 'k--', 'LineWidth', 0.8);
    yline(ax, dB(1/NF), ':', 'Color', s.eig.c, 'LineWidth', 0.9);
    plot(ax, xm, dB(Gm), s.cc.m, 'Color', s.cc.c, 'MarkerSize', cfg.style.ms);

    gpk = cf.ridge_gain(1, NF);  yP = dB(gpk);  blk = [0 0 0];
    plot(ax, 1+rho, yP, 'o', 'Color', s.cc.c, 'MarkerFaceColor', s.cc.c, 'MarkerSize', cfg.style.ms);
    plot(ax, 1-rho, yP, 'o', 'Color', s.cc.c, 'MarkerFaceColor', 'w',    'MarkerSize', cfg.style.ms);
    text(ax, 1-rho-0.17, -10.7, '$P_{-}$', 'Color', blk, 'FontSize', cfg.style.fs_annot);
    text(ax, 1+rho+0.06, -10.7, '$P_{+}$', 'Color', blk, 'FontSize', cfg.style.fs_annot);
    text(ax, 0.72, -8.5, 'con-focusing', 'Color', blk, 'FontSize', cfg.style.fs_annot);
    plot(ax, 0, dB(cofocus_gain(0, g, H, lam)), 's', 'Color', s.ff.c, 'MarkerFaceColor', s.ff.c, 'MarkerSize', cfg.style.ms);
    text(ax, 0.04, dB(cofocus_gain(0, g, H, lam)) - 1.7, 'steering', 'Color', blk, 'FontSize', cfg.style.fs_annot);
    text(ax, 1.05, -25.4, 'focusing', 'Color', blk, 'FontSize', cfg.style.fs_annot);
    text(ax, 1.55, dB(1/NF) + 0.5, 'eigenbound', 'Color', blk, 'FontSize', cfg.style.fs_annot);

    xlim(ax, [-0.04 2]);  ylim(ax, [-30 -8]);
    xlabel(ax, 'TX curvature $D/r_{\mathrm{t}}$ (RX co-focused)', 'FontSize', cfg.style.fs_label);
    ylabel(ax, 'normalized power gain $10\log_{10}G$ [dB]', 'FontSize', cfg.style.fs_label);

    cf.figure_finish(fig, 'fig12_focal_sweep', cfg);
end

function v = crest(x, rho, NF)
    tau = abs((x-1)/rho);
    if tau < 1e-9; v = 0; else; v = min(tau, 1/tau)/NF; end
end

function G = cofocus_gain(xc, g, H, lam)
    if xc == 0
        wt = cf.beam_focus(g.x, Inf, lam, +1);
        wr = cf.beam_focus(g.y, Inf, lam, -1);
    else
        z   = g.D/xc;
        sgn = -1;  if z >= g.D; sgn = 1; end
        wt  = cf.beam_focus(g.x, z,     lam, +1);
        wr  = cf.beam_focus(g.y, g.D-z, lam, sgn);
    end
    G = cf.array_gain(H, wt, wr);
end
