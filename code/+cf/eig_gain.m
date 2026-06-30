function G = eig_gain(H)
% =========================================================================
%  cf.EIG_GAIN  Exact rank-one eigenbound on the actual channel.
%
%  G = cf.EIG_GAIN(H) returns sigma_max(H)^2 / (N*M), the largest normalized
%  POWER gain any rank-one (single-stream) scheme can collect on the channel H
%  (M x N). This is the bound the con-focusing pair attains in leading constant
%  (Theorem 4); used as the "eigenbound" reference curve from the exact channel.
%
%  Author:  Marouan Mizmizi
%  E-mail:  marouan.mizmizi(at)polimi.it
%  Date:    2026-06-25
%  Version: 0
% =========================================================================

    [M, N] = size(H);
    s = svd(H);
    G = s(1)^2 / (N*M);
end
