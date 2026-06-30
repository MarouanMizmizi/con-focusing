% =========================================================================
%  run_campaigns.m  --  LAUNCHER for the con-focusing reproducibility suite.
%
%  Paper: "From Focusing to Con-Focusing: Optimal Power Transfer in
%          Line-of-Sight Near-Field MIMO".
%
%  HOW TO USE
%    1) set the FLAGS below to choose which results to generate;
%    2) adjust any parameter in the CONFIG section (this script is the single
%       source of all parameters);
%    3) run this script.
%  Each enabled campaign is a function in campaigns/ that draws its figure(s)
%  or prints its console summary, reusing the modular library in +cf/. Figures
%  are LEFT OPEN and, by default, NOT saved (set cfg.save_figures = true to
%  export them to cfg.fig_dir).
%
%  Requirements: MATLAB R2020a+ (exportgraphics), no toolboxes. Figure text is
%  rendered with the system LaTeX, so a LaTeX installation must be on the path
%  when cfg.save_figures = true.
%
%  Author:  Marouan Mizmizi
%  E-mail:  marouan.mizmizi(at)polimi.it
%  Date:    2026-06-25
%  Version: 0
% =========================================================================

clear;  clc;
here = fileparts(mfilename('fullpath'));
addpath(here);                              % exposes the +cf package (cf.*)
addpath(fullfile(here, 'campaigns'));       % campaign functions

% ============================ FLAGS ======================================
% Paper figures
flags.gains          = true;    % Fig. 7   gains vs N_F
flags.crossover_map  = true;    % Fig. 8   steering/focusing ratio map
flags.landscape      = true;    % Fig. 9   gain over the curvature plane
flags.eigenbound     = true;    % Fig. 10  approach to the eigenbound
flags.focal_sweep    = true;    % Fig. 5   gain along the con-focusing family
flags.acquisition    = true;    % Fig. 11-12  blind range acquisition
% Console validations (no figure)
flags.offboresight   = true;    % Cor. 2   tilt covariance
flags.depth_of_focus = true;    % Lemma 2  ranging tolerance
flags.blind_protocol = true;    % Sec. V   two-measurement range inversion

% ============================ CONFIG =====================================
cfg.save_figures = false;                   % default: keep figures open, do NOT save
cfg.fig_dir      = fullfile(here, '..', 'paper', 'Figures');
cfg.style        = cf.style();              % colours, sizes, LaTeX interpreters

% physical link parameters (carrier 30 GHz)
cfg.lambda  = 10e-3;                         % wavelength [m]
cfg.spacing = cfg.lambda/2;                  % half-wavelength element spacing
cfg.N       = 256;                           % elements on the larger (TX) array

% -- Fig. 7 : gains vs N_F --
cfg.gains.NF_line  = linspace(0.2, 30, 160);
cfg.gains.NF_eig   = linspace(0.2, 30, 44);
cfg.gains.NF_mark  = [0.5 1 2 3 5 8 12 16 20 25 30];
cfg.gains.rho_steer = [0.9 0.5 0.1];

% -- Fig. 10 : eigenbound (same grids/ratios as Fig. 7) --
cfg.eigenbound = cfg.gains;

% -- Fig. 8 : crossover ratio map --
cfg.crossover_map.NF_range  = [0.05 30];
cfg.crossover_map.rho_range = [0.02 1];
cfg.crossover_map.n_NF  = 480;
cfg.crossover_map.n_rho = 320;
cfg.crossover_map.clip_dB = 15;

% -- Fig. 9 : curvature-plane landscapes --
cfg.landscape.NF       = 10;
cfg.landscape.q_range  = [-10 12];
cfg.landscape.n_q      = 661;
cfg.landscape.rho_list = [0.9 0.5 0.1];

% -- Fig. 5 : focal sweep --
cfg.focal_sweep.NF  = 10;
cfg.focal_sweep.rho = 1/3;

% -- Fig. 11-12 : blind acquisition (Monte-Carlo) --
% MODE: 'testing' (fast, ~10 trials) | 'paper' (final, 2000 trials)
cfg.acquisition.mode    = 'testing';
cfg.acquisition.NF      = 10;
cfg.acquisition.rho     = 1/3;
cfg.acquisition.seed    = 7;
cfg.acquisition.Lpil    = 16;               % pilot averaging length
cfg.acquisition.Bfrac   = 0.10;             % fractional subcarrier bandwidth
cfg.acquisition.SNRdB_mc  = 5:5:40;
cfg.acquisition.SNRdB_crb = linspace(5, 40, 71);
cfg.acquisition.SNRdB_b   = [8 18];
cfg.acquisition.K_set   = [4 8 12];
cfg.acquisition.Kmax_b  = 16;
switch cfg.acquisition.mode
    case 'testing'; cfg.acquisition.nTrials = 10;   cfg.acquisition.NR = 300; cfg.acquisition.nSub = 3;
    case 'paper';   cfg.acquisition.nTrials = 2000; cfg.acquisition.NR = 600; cfg.acquisition.nSub = 5;
    otherwise; error('cfg.acquisition.mode must be ''testing'' or ''paper''.');
end

% -- Cor. 2 : off-boresight covariance --
cfg.offboresight.NF_eff    = [0.3 0.7 1.0 1.9472 3.0 6.0 12.0];
cfg.offboresight.tilts_deg = [0 0; 30 0; 30 45; 60 60];

% -- Lemma 2 : depth of focus --   rows [N_F rho]
cfg.depth_of_focus.cases = [20 0.25; 10 1.0];

% -- Sec. V : blind protocol --
cfg.blind_protocol.rho     = 1/3;
cfg.blind_protocol.NF_list = [5 8 12 20 30];

% ============================ DISPATCH ===================================
run = @(name, fn) feval_if(flags, name, fn, cfg);
run('gains',          @campaign_gains);
run('crossover_map',  @campaign_crossover_map);
run('landscape',      @campaign_landscape);
run('eigenbound',     @campaign_eigenbound);
run('focal_sweep',    @campaign_focal_sweep);
run('acquisition',    @campaign_acquisition);
run('offboresight',   @campaign_offboresight);
run('depth_of_focus', @campaign_depth_of_focus);
run('blind_protocol', @campaign_blind_protocol);
fprintf('Done. (figures left open; saving is %s)\n', ternary(cfg.save_figures, 'ON', 'OFF'));

% ---- local helpers ----
function feval_if(flags, name, fn, cfg)
    if isfield(flags, name) && flags.(name)
        fprintf('[%s]\n', name);  t0 = tic;
        fn(cfg);
        fprintf('   (%.1f s)\n', toc(t0));
    end
end

function s = ternary(c, a, b)
    if c; s = a; else; s = b; end
end
