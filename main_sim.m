%% main_sim.m
% Master Driver Script for K / Ar Multi-Species Collision & Ionization Simulation
% Requires all helper files in the same folder:
%   load_atomic_data.m, step_electron_mcc.m, step_heavy_mcc.m,
%   step_coulomb_mcc.m, plot_sim_results.m

clear; clc; close all;
rng('shuffle');
tic;

%% 1. Simulation Parameters
cfg.x_K = 0.50;             % Percentage of Potassium 
cfg.x_Ar = 1.0 - cfg.x_K;   % Percentage of Argon 
cfg.T_gas = 438.0;          % Gas temperature [K] (~165 C)
cfg.density = 2.5e19;       % Total initial gas density (K + Ar) [m^-3]
cfg.n_K_init = cfg.x_K * cfg.density;
cfg.n_Ar_init = cfg.x_Ar * cfg.density;

cfg.N_macro_tot = 10000;    % Total heavy-particle macroparticles
cfg.N_macro_K = round(cfg.x_K * cfg.N_macro_tot); % Total K Particles
cfg.N_macro_Ar = cfg.N_macro_tot - cfg.N_macro_K; % Total Ar Particles
cfg.macro_weight = cfg.density / cfg.N_macro_tot; 

cfg.V_accel = 120.0;      % Accelerating potential [V] (30.0 V for lab bias)
cfg.n_e_beam = 5.0e17;    % Effective electron density [m^-3]
cfg.N_elec = 4000;        % Number of tracked electron macroparticles
cfg.dt = 2.0e-11;         % Time step [ps]
cfg.t_total = 30.0e-9;    % Total duration [ns]
cfg.n_steps = round(cfg.t_total / cfg.dt);

% Physical Constants
phys.q_e = 1.60217663e-19;      % Elementary Charge
phys.m_e = 9.10938370e-31;      % Mass of electron
phys.amu = 1.66053907e-27;      % Atomic mass unit
phys.m_K = 39.0983 * phys.amu;  % Mass of a Potassium atom in kilograms 
phys.m_Ar = 39.9480 * phys.amu; % Mass of a Argon atom in kilograms 
phys.k_B = 1.380649e-23;        % Boltzmann constant
phys.eps_0 = 8.85418781e-12;    % Vacuum electric permittivity

%% 2. Load Cross Sections 
atomic = load_atomic_data(cfg.V_accel);

%% 3. Initialize Particle States & Velocities
state.K_charge  = zeros(cfg.N_macro_K, 1);
state.Ar_charge = zeros(cfg.N_macro_Ar, 1);

state.K_vel = sqrt(phys.k_B * cfg.T_gas / phys.m_K) * randn(cfg.N_macro_K, 3);
state.Ar_vel = sqrt(phys.k_B * cfg.T_gas / phys.m_Ar) * randn(cfg.N_macro_Ar, 3);

E_init_e = 0.32 + cfg.V_accel * rand(cfg.N_elec, 1);
v_init_e = sqrt(2 * E_init_e * phys.q_e / phys.m_e);
ct = 1 - 2*rand(cfg.N_elec, 1); st = sqrt(max(0, 1 - ct.^2)); ph = 2*pi*rand(cfg.N_elec, 1);
state.e_vel = v_init_e .* [st.*cos(ph), st.*sin(ph), ct];

stats = struct('eK_elastic', 0, 'eK_exc_4p', 0, 'eK_exc_high', 0, 'eK_ionization', 0, ...
    'eAr_elastic', 0, 'eAr_excitation', 0, 'eAr_ionization', 0, ...
    'KK_elastic', 0, 'ArAr_elastic', 0, 'KAr_elastic', 0, ...
    'Ion_K_CX', 0, 'Ion_Ar_CX', 0, 'Ion_ArK_CT', 0, 'ee_Coulomb', 0);

conc_K_hist  = zeros(cfg.n_steps, 20);
conc_Ar_hist = zeros(cfg.n_steps, 19);

%% 4. Main Time-Stepping Loop
for step = 1:cfg.n_steps
    [state, stats] = step_electron_mcc(state, stats, atomic, cfg, phys);
    [state, stats] = step_heavy_mcc(state, stats, atomic, cfg, phys);
    [state, stats] = step_coulomb_mcc(state, stats, cfg, phys);

    if cfg.N_macro_K > 0
        conc_K_hist(step, :) = accumarray(state.K_charge + 1, 1, [20, 1])' * cfg.macro_weight;
    end
    if cfg.N_macro_Ar > 0
        conc_Ar_hist(step, :) = accumarray(state.Ar_charge + 1, 1, [19, 1])' * cfg.macro_weight;
    end
end

elapsed = toc;
fprintf('\nCompleted %d steps in %.2f seconds (%.0f steps/sec)!\n', ...
    cfg.n_steps, elapsed, cfg.n_steps / elapsed);

%% 5. Print Tables & Plot Figures
plot_sim_results(conc_K_hist, conc_Ar_hist, stats, atomic, cfg);