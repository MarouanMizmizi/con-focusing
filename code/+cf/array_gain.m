function G = array_gain(H, wt, wr)
% =========================================================================
%  cf.ARRAY_GAIN  Normalized power gain of a beamformer pair on a channel.
%
%  G = cf.ARRAY_GAIN(H, wt, wr) returns the normalized POWER gain
%
%       G = |wr' * H * wt|^2 / (N*M)   in [0, 1],
%
%  for transmit/receive weights wt (N x 1) and wr (M x 1). The weights are
%  expected unit-norm-per-element (|wt_n| = 1/sqrt(N), |wr_m| = 1/sqrt(M)); the
%  1/(N*M) makes G = 1 iff all N*M element pairs combine coherently. All gains
%  in this suite are POWER (SNR) quantities; dB = 10*log10(G).
%
%  Author:  Marouan Mizmizi
%  E-mail:  marouan.mizmizi(at)polimi.it
%  Date:    2026-06-25
%  Version: 0
% =========================================================================

    N = numel(wt);  M = numel(wr);
    G = abs(wr' * H * wt)^2 / (N * M);
end
