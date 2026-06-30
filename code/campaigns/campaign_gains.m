function campaign_gains(cfg)
% =========================================================================
%  CAMPAIGN_GAINS  Figure 7: normalized power gain vs N_F.
%
%  Closed-form gains (lines) validated by the exact spherical channel
%  (markers). Focusing, con-focusing and the rank-one eigenbound depend on N_F
%  only; steering also on the aperture ratio rho, drawn for cfg.gains.rho_steer.
%  con-focusing rides the eigenbound; focusing decays as 1/N_F^2.
%
%  Reuses: cf.LINK, cf.CHANNEL_FULL, cf.SCHEME_PAIR, cf.ARRAY_GAIN,
%          cf.EIG_GAIN, cf.GAIN_FOCUS, cf.GAIN_STEER, cf.RIDGE_GAIN.
%
%  Author:  Marouan Mizmizi
%  E-mail:  marouan.mizmizi(at)polimi.it
%  Date:    2026-06-25
%  Version: 0
% =========================================================================

    p   = cfg.gains;
    lam = cfg.lambda;
    dB  = @(g) 10*log10(max(g, 1e-12));
    s   = cfg.style.sty;

    % ---- rho-independent closed-form lines ----
    Gfoc = cf.gain_focus(p.NF_line);
    Gcf  = arrayfun(@(v) cf.ridge_gain(1, v), p.NF_line);

    % ---- eigenbound from the exact channel (rho = 1) ----
    Geig = zeros(size(p.NF_eig));
    for j = 1:numel(p.NF_eig)
        g = cf.link(cfg, p.NF_eig(j), 1);
        Geig(j) = cf.eig_gain(cf.channel_full(g.pt, g.pr, lam));
    end

    % ---- exact-channel markers (rho = 1: focusing, con-focusing) ----
    mfoc = zeros(size(p.NF_mark));  mcf = zeros(size(p.NF_mark));
    for j = 1:numel(p.NF_mark)
        g = cf.link(cfg, p.NF_mark(j), 1);
        H = cf.channel_full(g.pt, g.pr, lam);
        [wt, wr]   = cf.scheme_pair('focus', g, lam);  mfoc(j) = cf.array_gain(H, wt, wr);
        mcf(j)     = best_confocus(g, H, lam);
    end

    [fig, ax] = cf.figure_new(cfg);
    hEig = plot(ax, p.NF_eig, dB(Geig), 'Color', [0 0 0], 'LineWidth', 0.8);

    % ---- steering family (one colour, rho labelled) ----
    hFf = gobjects(1, numel(p.rho_steer));
    for i = 1:numel(p.rho_steer)
        rho = p.rho_steer(i);
        Gff = cf.gain_steer(p.NF_line, rho);
        mff = zeros(size(p.NF_mark));
        for j = 1:numel(p.NF_mark)
            g = cf.link(cfg, p.NF_mark(j), rho);
            H = cf.channel_full(g.pt, g.pr, lam);
            [wt, wr] = cf.scheme_pair('steer', g, lam);
            mff(j) = cf.array_gain(H, wt, wr);
        end
        hFf(i) = plot(ax, p.NF_line, dB(Gff), '--', 'Color', s.ff.c, 'LineWidth', cfg.style.lw);
        plot(ax, p.NF_mark, dB(mff), 's', 'Color', s.ff.c, 'MarkerFaceColor', s.ff.c, 'MarkerSize', cfg.style.ms);
        loff = 1.0;  if rho > 0.8; loff = 1.7; end
        text(ax, 25, dB(cf.gain_steer(25, rho)) + loff, sprintf('$\\rho{=}%.1f$', rho), ...
             'Color', s.ff.c, 'FontSize', cfg.style.fs_annot, 'HorizontalAlignment', 'center');
    end

    hFoc = plot(ax, p.NF_line, dB(Gfoc), '-', 'Color', s.foc.c, 'LineWidth', cfg.style.lw);
    hCf  = plot(ax, p.NF_line, dB(Gcf),  '-', 'Color', s.cc.c,  'LineWidth', cfg.style.lw);
    plot(ax, p.NF_mark, dB(mfoc), 'o', 'Color', s.foc.c, 'MarkerSize', cfg.style.ms);
    plot(ax, p.NF_mark, dB(mcf),  '^', 'Color', s.cc.c,  'MarkerSize', cfg.style.ms);

    xlim(ax, [0 30]);  ylim(ax, [-32 2]);
    xlabel(ax, '$N_{\mathrm{F}}$', 'FontSize', cfg.style.fs_label);
    ylabel(ax, 'normalized power gain [dB]', 'FontSize', cfg.style.fs_label);
    legend(ax, [hCf hEig hFf(1) hFoc], {'con-focusing', 'eigenbound', 'steering', 'focusing'}, ...
           'Location', 'northeast', 'FontSize', cfg.style.fs_legend);

    cf.figure_finish(fig, 'fig01a_gains_vs_NF', cfg);
end

% ---- best of the two con-focal centres on the exact channel ----
function G = best_confocus(g, H, lam)
    [wt, wr] = cf.scheme_pair('confocus', g, lam);     Gp = cf.array_gain(H, wt, wr);
    [wt, wr] = cf.scheme_pair('confocus_ext', g, lam); Gm = cf.array_gain(H, wt, wr);
    G = max(Gp, Gm);
end
