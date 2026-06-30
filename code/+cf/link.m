function geom = link(cfg, NF, rho)
% =========================================================================
%  cf.LINK  Build a boresight two-ULA link geometry for a target (N_F, rho).
%
%  geom = cf.LINK(cfg, NF, rho) returns a struct describing a boresight link
%  with half-wavelength ULAs whose apertures realize the link Fresnel number
%  NF and aperture ratio rho. The larger (transmit) array has cfg.N elements;
%  the receive array has M = round((N-1)*rho)+1, so the realized rho may differ
%  slightly from the request (geom.rho holds the realized value). The range is
%  set by D = Lt*Lr/(lambda*NF). Fields:
%     .x .y      along-axis element coordinates (N x 1, M x 1)
%     .pt .pr    3-D element positions (N x 3, M x 3)  [for cf.CHANNEL_FULL]
%     .N .M .Lt .Lr .D .rho .NF
%
%  This is the central geometry builder; every boresight campaign calls it.
%
%  Author:  Marouan Mizmizi
%  E-mail:  marouan.mizmizi(at)polimi.it
%  Date:    2026-06-25
%  Version: 0
% =========================================================================

    lam = cfg.lambda;  d = cfg.spacing;  N = cfg.N;
    M   = round((N-1)*rho) + 1;
    Lt  = (N-1)*d;  Lr = (M-1)*d;
    rho = (M-1)/(N-1);                                 % realized aperture ratio
    D   = Lt*Lr/(lam*NF);

    geom.x  = ((0:N-1) - (N-1)/2).' * d;
    geom.y  = ((0:M-1) - (M-1)/2).' * d;
    geom.pt = cf.ula(N, d, [0 0 0]);
    geom.pr = cf.ula(M, d, [0 0 D]);
    geom.N  = N;  geom.M = M;  geom.Lt = Lt;  geom.Lr = Lr;
    geom.D  = D;  geom.rho = rho;  geom.NF = NF;
end
