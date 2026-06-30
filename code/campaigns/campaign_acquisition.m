function campaign_acquisition(cfg)
% =========================================================================
%  CAMPAIGN_ACQUISITION  Figures 11-12: geometry-free blind acquisition.
%
%  (11) fig06_acq_rmse : relative RMSE of the range estimate D-hat vs per-probe
%       SNR gamma, against the Cramer-Rao bound, for K = cfg.acquisition.K_set.
%  (12) fig07_acq_gain : normalized con-focusing gain built on D-hat vs the
%       number of probes K, for two SNRs, against the D-known optimum.
%
%  The per-probe gain G(c;D) is deterministic; only its ESTIMATE is noisy
%  (Gaussian, Var = (2*gamma*G+1)/(L*gamma^2)). A noiseless, subcarrier-averaged
%  power-gain table over (probe-design range, true range) is precomputed ONCE
%  with cf.CHANNEL_FULL; the Monte-Carlo is then table lookup + Gaussian noise +
%  ML argmax (no channel rebuilt inside the trial loop).
%
%  Author:  Marouan Mizmizi
%  E-mail:  marouan.mizmizi(at)polimi.it
%  Date:    2026-06-25
%  Version: 0
% =========================================================================

    p   = cfg.acquisition;
    lam = cfg.lambda;
    rng(p.seed);

    g0   = cf.link(cfg, p.NF, p.rho);                  % rho ~ 1/3 geometry
    N = g0.N;  M = g0.M;  rho = g0.rho;  Dtrue = g0.D;
    x = g0.x;  y = g0.y;  Lr = g0.Lr;  k0 = 2*pi/lam;
    NR = p.NR;  nSub = p.nSub;  Lpil = p.Lpil;

    Rgrid = Dtrue * linspace(0.55, 1.7, NR);
    [~, jt] = min(abs(Rgrid - Dtrue));  Rgrid(jt) = Dtrue;

    % ---- precompute noiseless power-gain tables (external con-focal probe) ----
    rt_des = Rgrid/(1-rho);  rr_des = rho*Rgrid/(1-rho);
    Wt = exp(1i*k0*sqrt(x.^2 + rt_des.^2)) / sqrt(N);  % N x NR (external: +jk)
    Wr = exp(1i*k0*sqrt(y.^2 + rr_des.^2)) / sqrt(M);  % M x NR
    wt_ff = ones(N,1)/sqrt(N);  wr_ff = ones(M,1)/sqrt(M);
    wr_nf = exp(-1i*k0*sqrt(y.^2 + (Lr^2/lam)^2)) / sqrt(M);
    if nSub == 1; lams = lam; else; lams = lam*(1 + p.Bfrac*linspace(-0.5,0.5,nSub)); end

    T = zeros(NR, NR);  G0 = zeros(1, NR);  G1 = zeros(1, NR);
    for sidx = 1:nSub
        pt = cf.ula(N, cfg.spacing, [0 0 0]);
        for j = 1:NR
            pr = cf.ula(M, cfg.spacing, [0 0 Rgrid(j)]);
            H  = cf.channel_full(pt, pr, lams(sidx));            % M x N
            gv = abs(sum((Wr' * H) .* Wt.', 2)) / sqrt(N*M);     % NR x 1 field
            T(:, j) = T(:, j) + gv.^2;
            G0(j)   = G0(j) + abs(wr_ff' * H * wt_ff)^2 / (N*M);
            G1(j)   = G1(j) + abs(wr_nf' * H * wt_ff)^2 / (N*M);
        end
    end
    T = T/nSub;  G0 = G0/nSub;  G1 = G1/nSub;

    dT = zeros(NR, NR);
    for i = 1:NR; dT(i,:) = gradient(T(i,:), Rgrid); end
    dG0 = gradient(G0, Rgrid);  dG1 = gradient(G1, Rgrid);
    Gopt = T(jt, jt);

    % ---- panel (a): CRB + Monte-Carlo RMSE vs SNR ----
    Kset = p.K_set;  Kmax_a = max(Kset);
    CRB = zeros(numel(Kset), numel(p.SNRdB_crb));
    for ig = 1:numel(p.SNRdB_crb)
        gam = 10^(p.SNRdB_crb(ig)/10);
        tFF = dG0(jt)^2/(2*gam*G0(jt)+1);
        tNF = dG1(jt)^2/(2*gam*G1(jt)+1);
        tBest = max(dT(:,jt).^2 ./ (2*gam*T(:,jt)+1));
        for iK = 1:numel(Kset)
            J = Lpil*gam^2*(tFF + tNF + (Kset(iK)-2)*tBest);
            CRB(iK, ig) = sqrt(1/J)/Dtrue;
        end
    end
    RMSE = zeros(numel(Kset), numel(p.SNRdB_mc));
    for ig = 1:numel(p.SNRdB_mc)
        gam = 10^(p.SNRdB_mc(ig)/10);  err2 = zeros(numel(Kset), 1);
        for t = 1:p.nTrials
            dh = run_trial(gam, Kmax_a);
            err2 = err2 + ((dh(Kset).' - Dtrue)/Dtrue).^2;
        end
        RMSE(:, ig) = sqrt(err2 / p.nTrials);
    end

    % ---- panel (b): achieved gain vs K, two SNRs ----
    gainK = zeros(numel(p.SNRdB_b), p.Kmax_b);
    for ig = 1:numel(p.SNRdB_b)
        gam = 10^(p.SNRdB_b(ig)/10);  acc = zeros(1, p.Kmax_b);
        for t = 1:p.nTrials
            dh  = run_trial(gam, p.Kmax_b);
            dhc = min(max(dh, Rgrid(1)), Rgrid(end));
            acc = acc + interp1(Rgrid, T(:, jt), dhc, 'linear');
        end
        gainK(ig, :) = acc / p.nTrials;
    end

    % ---- draw (a) ----
    dB = @(v) 10*log10(max(v, 1e-12));
    s  = cfg.style.sty;  cols = {s.cc.c, s.ff.c, s.pp.c};  mk = {'o','s','^'};
    [figA, axA] = cf.figure_new(cfg);  set(axA, 'YScale', 'log');
    hK = gobjects(1, numel(Kset));
    for iK = 1:numel(Kset)
        plot(axA, p.SNRdB_crb, 100*CRB(iK,:), '--', 'Color', cols{iK}, 'LineWidth', cfg.style.lw);
        hK(iK) = plot(axA, p.SNRdB_mc, 100*RMSE(iK,:), ['-' mk{iK}], 'Color', cols{iK}, ...
                      'MarkerFaceColor', cols{iK}, 'LineWidth', cfg.style.lw, 'MarkerSize', cfg.style.ms);
    end
    xlim(axA, [p.SNRdB_crb(1) p.SNRdB_crb(end)]);
    xlabel(axA, 'SNR $\gamma$ [dB]', 'FontSize', cfg.style.fs_label);
    ylabel(axA, 'relative range RMSE [\%]', 'FontSize', cfg.style.fs_label);
    legend(axA, hK, arrayfun(@(kk) sprintf('$K=%d$', kk), Kset, 'uni', 0), ...
           'Location', 'southwest', 'FontSize', cfg.style.fs_legend);
    cf.figure_finish(figA, 'fig06_acq_rmse', cfg);

    % ---- draw (b) ----
    [figB, axB] = cf.figure_new(cfg);
    yline(axB, dB(Gopt), '--', 'Color', [0 0 0], 'LineWidth', 0.8);
    colsB = {s.ff.c, s.cc.c};  mkB = {'s','o'};  hB = gobjects(1, numel(p.SNRdB_b));
    for ig = 1:numel(p.SNRdB_b)
        hB(ig) = plot(axB, 1:p.Kmax_b, dB(gainK(ig,:)), ['-' mkB{ig}], 'Color', colsB{ig}, ...
                      'MarkerFaceColor', colsB{ig}, 'LineWidth', cfg.style.lw, 'MarkerSize', cfg.style.ms);
    end
    xlim(axB, [1 p.Kmax_b]);  xticks(axB, 2:2:p.Kmax_b);
    xlabel(axB, 'number of probes $K$', 'FontSize', cfg.style.fs_label);
    ylabel(axB, 'normalized power gain [dB]', 'FontSize', cfg.style.fs_label);
    text(axB, p.Kmax_b-0.3, dB(Gopt)+0.35, 'oracle (known $D$)', 'HorizontalAlignment', 'right', 'FontSize', cfg.style.fs_annot);
    legend(axB, hB, arrayfun(@(v) sprintf('$\\gamma=%d$ dB', v), p.SNRdB_b, 'uni', 0), ...
           'Location', 'southeast', 'FontSize', cfg.style.fs_legend);
    cf.figure_finish(figB, 'fig07_acq_gain', cfg);

    % ---- nested: one Monte-Carlo trial (ML over the candidate range) ----
    function dh = run_trial(gam, Kupto)
        measG = zeros(Kupto, 1);  Gmod = zeros(Kupto, NR);  dh = zeros(1, Kupto);
        ihat = jt;
        for kk = 1:Kupto
            if kk == 1
                gtrue = G0(jt);  Grow = G0;
            elseif kk == 2
                gtrue = G1(jt);  Grow = G1;
            else
                fish = dT(:,ihat).^2 ./ (2*gam*T(:,ihat)+1);
                [~, ides] = max(fish);
                gtrue = T(ides, jt);  Grow = T(ides, :);
            end
            v = (2*gam*max(gtrue,0) + 1) / (Lpil*gam^2);
            measG(kk) = gtrue + sqrt(v)*randn;  Gmod(kk,:) = Grow;
            vmod  = (2*gam*max(Gmod(1:kk,:),0) + 1) / (Lpil*gam^2);
            resid = measG(1:kk) - Gmod(1:kk,:);
            ll = -sum(resid.^2 ./ (2*vmod) + 0.5*log(vmod), 1);
            [~, ihat] = max(ll);
            if ihat > 1 && ihat < NR
                y1 = ll(ihat-1);  y2 = ll(ihat);  y3 = ll(ihat+1);  den = y1 - 2*y2 + y3;
                if den < 0
                    dh(kk) = interp1(1:NR, Rgrid, ihat + 0.5*(y1 - y3)/den, 'linear');
                else
                    dh(kk) = Rgrid(ihat);
                end
            else
                dh(kk) = Rgrid(ihat);
            end
        end
    end
end
