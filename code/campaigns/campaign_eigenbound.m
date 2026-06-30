function campaign_eigenbound(cfg)
% =========================================================================
%  CAMPAIGN_EIGENBOUND  Figure 10: approach to the rank-one eigenbound.
%
%  SNR-normalized gain N_F*G vs N_F, so the leading constants show as plateaus:
%  con-focusing rides the eigenbound (N_F*G -> 1), steering saturates a factor
%  rho below (shown for cfg.eigenbound.rho_steer), focusing collapses
%  (N_F*G -> 0). Lines: closed form / exact eigenbound; markers: exact channel.
%
%  Reuses the same library calls as CAMPAIGN_GAINS; differs only by the N_F
%  factor and the axis limits.
%
%  Author:  Marouan Mizmizi
%  E-mail:  marouan.mizmizi(at)polimi.it
%  Date:    2026-06-25
%  Version: 0
% =========================================================================

    p   = cfg.eigenbound;
    lam = cfg.lambda;
    dB  = @(g) 10*log10(max(g, 1e-12));
    s   = cfg.style.sty;

    Gfoc = p.NF_line .* cf.gain_focus(p.NF_line);
    Gcf  = p.NF_line .* arrayfun(@(v) cf.ridge_gain(1, v), p.NF_line);
    Geig = zeros(size(p.NF_eig));
    for j = 1:numel(p.NF_eig)
        g = cf.link(cfg, p.NF_eig(j), 1);
        Geig(j) = p.NF_eig(j) * cf.eig_gain(cf.channel_full(g.pt, g.pr, lam));
    end

    mfoc = zeros(size(p.NF_mark));  mcf = zeros(size(p.NF_mark));
    for j = 1:numel(p.NF_mark)
        g = cf.link(cfg, p.NF_mark(j), 1);
        H = cf.channel_full(g.pt, g.pr, lam);
        [wt, wr] = cf.scheme_pair('focus', g, lam);
        mfoc(j)  = p.NF_mark(j) * cf.array_gain(H, wt, wr);
        [wt, wr] = cf.scheme_pair('confocus', g, lam);     Gp = cf.array_gain(H, wt, wr);
        [wt, wr] = cf.scheme_pair('confocus_ext', g, lam); Gm = cf.array_gain(H, wt, wr);
        mcf(j)   = p.NF_mark(j) * max(Gp, Gm);
    end

    [fig, ax] = cf.figure_new(cfg);
    hEig = plot(ax, p.NF_eig, dB(Geig), 'Color', [0 0 0], 'LineWidth', 0.8);

    hFf = gobjects(1, numel(p.rho_steer));
    for i = 1:numel(p.rho_steer)
        rho = p.rho_steer(i);
        Gff = p.NF_line .* cf.gain_steer(p.NF_line, rho);
        mff = zeros(size(p.NF_mark));
        for j = 1:numel(p.NF_mark)
            g = cf.link(cfg, p.NF_mark(j), rho);
            H = cf.channel_full(g.pt, g.pr, lam);
            [wt, wr] = cf.scheme_pair('steer', g, lam);
            mff(j) = p.NF_mark(j) * cf.array_gain(H, wt, wr);
        end
        hFf(i) = plot(ax, p.NF_line, dB(Gff), '--', 'Color', s.ff.c, 'LineWidth', cfg.style.lw);
        plot(ax, p.NF_mark, dB(mff), 's', 'Color', s.ff.c, 'MarkerFaceColor', s.ff.c, 'MarkerSize', cfg.style.ms);
        loff = 0.55;  if rho > 0.8; loff = 1.1; end
        text(ax, 25, dB(25*cf.gain_steer(25, rho)) + loff, sprintf('$\\rho{=}%.1f$', rho), ...
             'Color', s.ff.c, 'FontSize', cfg.style.fs_annot, 'HorizontalAlignment', 'center');
    end

    hFoc = plot(ax, p.NF_line, dB(Gfoc), '-', 'Color', s.foc.c, 'LineWidth', cfg.style.lw);
    hCf  = plot(ax, p.NF_line, dB(Gcf),  '-', 'Color', s.cc.c,  'LineWidth', cfg.style.lw);
    plot(ax, p.NF_mark, dB(mfoc), 'o', 'Color', s.foc.c, 'MarkerSize', cfg.style.ms);
    plot(ax, p.NF_mark, dB(mcf),  '^', 'Color', s.cc.c,  'MarkerSize', cfg.style.ms);

    xlim(ax, [0 30]);  ylim(ax, [-17 1]);
    xlabel(ax, '$N_{\mathrm{F}}$', 'FontSize', cfg.style.fs_label);
    ylabel(ax, 'SNR-normalized gain $N_{\mathrm{F}}\,G$ [dB]', 'FontSize', cfg.style.fs_label);
    legend(ax, [hCf hEig hFf(1) hFoc], {'con-focusing', 'eigenbound', 'steering', 'focusing'}, ...
           'Location', 'southwest', 'FontSize', cfg.style.fs_legend);

    cf.figure_finish(fig, 'fig05_eigenbound_constants', cfg);
end
