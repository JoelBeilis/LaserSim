%% main_sim.m
% Full 2.5D Self-Consistent PIC-MCC Solver for K / Ar Plasma Mixtures
% Couples:
%   1. Li Lin's build_poisson_A_BC.m (Sparse 2D Poisson Solver on Sizable Mesh)
%   2. Bilinear Cloud-in-Cell (CIC) Scatter/Gather & 3D Boris Pusher (step_pic_push.m)
%   3. Multi-Harmonic Nd:YAG Photoionization (1064 / 532 / 355 nm) + Lennon et al. MCC
%   4. Heavy-Particle Elastic & Charge Exchange/Transfer (step_heavy_mcc.m)
%   5. Takizuka-Abe e- + e- Coulomb Thermalization (step_coulomb_mcc.m)

clear; clc; close all;
rng('shuffle');
tic;

scriptDir = fileparts(mfilename('fullpath'));
if ~isempty(scriptDir)
    cd(scriptDir);
    addpath(scriptDir);
end

%% 1. Physical Constants & User Simulation Parameters
phys.q_e = 1.60217663e-19;      % Elementary charge [C]
phys.m_e = 9.10938370e-31;      % Mass of an electron [kg]
phys.amu = 1.66053907e-27;      % Atomic mass unit [kg]
phys.m_K = 39.0983 * phys.amu;  % Mass of a Potassium atom [kg]
phys.m_Ar = 39.9480 * phys.amu; % Mass of an Argon atom [kg]
phys.k_B = 1.380649e-23;        % Boltzmann constant [J/K]
phys.eps_0 = 8.85418781e-12;    % Vacuum electric permittivity [F/m]
phys.mu_0 = 4 * pi * 1e-7;      % Vacuum magnetic permeability [H/m]

% Mixture & Gas Parameters
cfg.x_K = 0.50;             % Potassium fraction (0 <= x_K <= 1)
cfg.x_Ar = 1.0 - cfg.x_K;   % Argon fraction
cfg.T_gas = 438.0;          % Gas temperature [K] (~165 C)
cfg.n_total_init = 2.5e19;  % Total neutral gas background density [m^-3]
cfg.n_K_init = cfg.x_K  * cfg.n_total_init;
cfg.n_Ar_init = cfg.x_Ar * cfg.n_total_init;

% =========================================================================
%  LASER WAVELENGTH SELECTOR (CHANGE ONLY THIS VARIABLE)
%  Allowed inputs: 1064 | 532 | 355   (Units: nm)
%    1064 -> 2500 mJ/pulse (2.50 J), h*nu = 1.165 eV (4-photon MPI, E_e0 = 0.32 eV)
%    532  -> 1400 mJ/pulse (1.40 J), h*nu = 2.331 eV (2-photon MPI, E_e0 = 0.32 eV)
%    355  ->  750 mJ/pulse (0.75 J), h*nu = 3.492 eV (2-photon MPI, E_e0 = 2.64 eV)
% =========================================================================
cfg.laser_lambda_nm = 355;    % <--- ALLOWED INPUTS: 1064, 532, 355

cfg.tau_laser = 10.0e-9;      % 10 ns pulse duration
cfg.d_beam = 0.010;           % 10 mm beam diameter
cfg.y_beam_center = 0.020;    % Midline (y = 20 mm)
cfg.n_passes = 10;            % Number of multi-pass cavity reflections

% Automatically configure pulse energy, multiphoton order, and photoelectron energy
cfg = configure_laser_specs(cfg, phys);

% Sizable 2D Chamber Mesh (80 mm x 40 mm, h = 0.5 mm -> 13,041 nodes)
cfg.Lx = 0.08;
cfg.Ly = 0.04;
cfg.Nx = 161;
cfg.Ny = 81;
cfg.h = cfg.Lx / (cfg.Nx - 1);   % Uniform square cell h = 0.5 mm
cfg.x = linspace(0, cfg.Lx, cfg.Nx);
cfg.y = linspace(0, cfg.Ly, cfg.Ny);
[grid.X, grid.Y] = meshgrid(cfg.x, cfg.y);

% Electrode Bias & External Magnet
cfg.V_neg = -30.0;                % Cathode (-) bias [V]
cfg.V_pos = 15.0;                 % Grounded collector (+) [V]
cfg.M_dipole = 0.025;             % External magnet dipole moment [A*m^2]
cfg.x_mag = cfg.Lx / 2;           % Centered at x = 40 mm
cfg.y_mag = -0.010;               % 10 mm standoff below bottom wall

% Macroparticle & Realistic Plasma Weighting
cfg.N_macro_tot = 30000;          % Heavy-particle macroparticles
cfg.N_macro_K = round(cfg.x_K * cfg.N_macro_tot);
cfg.N_macro_Ar = cfg.N_macro_tot - cfg.N_macro_K;

cfg.N_laser_pairs = 5000;            % Target macroparticle pairs spawned over 10 ns
beam_vol = 0.040 * cfg.d_beam * 1.0; % 40 mm x 10 mm x 1 m
cfg.plasma_weight = (cfg.n_plasma_ref * beam_vol) / cfg.N_laser_pairs;
cfg.n_e_beam = cfg.n_plasma_ref;

% Timing Controls
cfg.dt = 2.0e-12;           % Time between step [ps]
cfg.t_total = 35.0e-9;      % Total sim time [ns]
cfg.n_steps = round(cfg.t_total / cfg.dt);
cfg.laser_steps = round(cfg.tau_laser / cfg.dt);
cfg.pairs_per_step = cfg.N_laser_pairs / cfg.laser_steps;

fprintf('Laser Config: %d nm | %.2f J/pulse | %d-photon MPI | E_e0 = %.2f eV | n_plasma = %.2e m^-3\n', ...
    cfg.laser_lambda_nm, cfg.E_pulse_J, cfg.n_photons_mpi, cfg.E_photo_eV, cfg.n_plasma_ref);

%% 2. Assemble & Pre-Factorize Sparse Poisson Matrix via build_poisson_A_BC
BC = zeros(cfg.Ny, cfg.Nx);
grid.b_base = zeros(cfg.Ny * cfg.Nx, 1);

% Insulating outer walls (Neumann: BC = 2)
BC(1, :) = 2; BC(cfg.Ny, :) = 2;
BC(:, 1) = 2; BC(:, cfg.Nx) = 2;

% Internal Electrodes (Dirichlet: BC = 1)
grid.j_neg = round(0.005 / cfg.h) + 1;   % y = 5 mm
grid.j_pos = round(0.035 / cfg.h) + 1;   % y = 35 mm
grid.i_start = round(0.020 / cfg.h) + 1; % x = 20 mm
grid.i_end = round(0.060 / cfg.h) + 1;   % x = 60 mm

for i = grid.i_start:grid.i_end
    BC(grid.j_neg, i) = 1;
    grid.b_base(sub2ind([cfg.Ny, cfg.Nx], grid.j_neg, i)) = cfg.V_neg;
    
    BC(grid.j_pos, i) = 1;
    grid.b_base(sub2ind([cfg.Ny, cfg.Nx], grid.j_pos, i)) = cfg.V_pos;
end

grid.BC = BC;
grid.interior_idx = find(BC == 0);
fprintf('Assembling and factorizing %d x %d Poisson matrix...\n', cfg.Ny*cfg.Nx, cfg.Ny*cfg.Nx);
A = build_poisson_A_BC(BC);
grid.dA = decomposition(A);

% Static Magnetic Field B(x,y)
rx = grid.X - cfg.x_mag;
ry = grid.Y - cfg.y_mag;
r2 = rx.^2 + ry.^2 + 1e-7;
r5 = r2.^2.5;
grid.Bx = (phys.mu_0 / (4*pi)) .* (3 .* rx .* ry .* cfg.M_dipole) ./ r5;
grid.By = (phys.mu_0 / (4*pi)) .* (cfg.M_dipole .* (2.*ry.^2 - rx.^2)) ./ r5;

%% 3. Load Cross Sections & Initialize Neutral Gas Macroparticles
atomic = load_atomic_data(200.0);

state.K_pos = [cfg.Lx * rand(cfg.N_macro_K, 1), cfg.Ly * rand(cfg.N_macro_K, 1)];
state.K_vel = sqrt(phys.k_B * cfg.T_gas / phys.m_K) * randn(cfg.N_macro_K, 3);
state.K_charge = zeros(cfg.N_macro_K, 1);

state.Ar_pos = [cfg.Lx * rand(cfg.N_macro_Ar, 1), cfg.Ly * rand(cfg.N_macro_Ar, 1)];
state.Ar_vel = sqrt(phys.k_B * cfg.T_gas / phys.m_Ar) * randn(cfg.N_macro_Ar, 3);
state.Ar_charge = zeros(cfg.N_macro_Ar, 1);

% Electrons start empty and are continuously photoionized over the 10 ns laser pulse
state.e_pos = zeros(0, 2);
state.e_vel = zeros(0, 3);
v0_photo = sqrt(2 * (cfg.E_photo_eV * phys.q_e) / phys.m_e);

stats = struct('eK_elastic', 0, 'eK_exc_4p', 0, 'eK_exc_high', 0, 'eK_ionization', 0, ...
               'eAr_elastic', 0, 'eAr_excitation', 0, 'eAr_ionization', 0, ...
               'KK_elastic', 0, 'ArAr_elastic', 0, 'KAr_elastic', 0, ...
               'Ion_K_CX', 0, 'Ion_Ar_CX', 0, 'Ion_ArK_CT', 0, 'ee_Coulomb', 0, ...
               'collected_pos', 0, 'lost_neg', 0, 'lost_wall', 0, 'ions_neutralized', 0);

conc_K_hist = zeros(cfg.n_steps, 20);
conc_Ar_hist = zeros(cfg.n_steps, 19);
elec_hist = zeros(cfg.n_steps, 1);

%% 4. Main Self-Consistent 2.5D PIC-MCC Loop
fprintf('Running %d PIC-MCC steps (%.1f ns) with %d nm laser...\n', ...
    cfg.n_steps, cfg.t_total*1e9, cfg.laser_lambda_nm);

for step = 1:cfg.n_steps
    % Step 0: Continuous Laser Photoionization during 0 <= t <= 10 ns
    if step <= cfg.laser_steps
        n_spawn = floor(cfg.pairs_per_step) + (rand() < mod(cfg.pairs_per_step, 1));
        if n_spawn > 0
            if cfg.N_macro_K > 0
                % Standard Case: Photoionize Potassium (K -> K+ + e-)
                neut_K = find(state.K_charge == 0);
                if ~isempty(neut_K)
                    n_spawn = min(n_spawn, length(neut_K));
                    chosen_K = neut_K(randperm(length(neut_K), n_spawn));

                    new_xy = [0.020 + 0.040 * rand(n_spawn, 1), ...
                        (cfg.y_beam_center - cfg.d_beam/2) + cfg.d_beam * rand(n_spawn, 1)];
                    state.K_pos(chosen_K, :) = new_xy;
                    state.K_charge(chosen_K)   = 1;

                    ct = 1 - 2*rand(n_spawn, 1); st = sqrt(max(0, 1 - ct.^2)); ph = 2*pi*rand(n_spawn, 1);
                    new_v = v0_photo .* [st.*cos(ph), st.*sin(ph), ct];
                    state.e_pos = [state.e_pos; new_xy];
                    state.e_vel = [state.e_vel; new_v];
                end

            elseif cfg.N_macro_Ar > 0 % Allows for pure Ar or purely K
                % Pure Argon Fallback (when cfg.x_K == 0): Photoionize Argon (Ar -> Ar+ + e-)
                neut_Ar = find(state.Ar_charge == 0);
                if ~isempty(neut_Ar)
                    n_spawn = min(n_spawn, length(neut_Ar));
                    chosen_Ar = neut_Ar(randperm(length(neut_Ar), n_spawn));

                    new_xy = [0.020 + 0.040 * rand(n_spawn, 1), ...
                        (cfg.y_beam_center - cfg.d_beam/2) + cfg.d_beam * rand(n_spawn, 1)];
                    state.Ar_pos(chosen_Ar, :) = new_xy;
                    state.Ar_charge(chosen_Ar)   = 1;

                    ct = 1 - 2*rand(n_spawn, 1); st = sqrt(max(0, 1 - ct.^2)); ph = 2*pi*rand(n_spawn, 1);
                    new_v = v0_photo .* [st.*cos(ph), st.*sin(ph), ct];
                    state.e_pos = [state.e_pos; new_xy];
                    state.e_vel = [state.e_vel; new_v];
                end
            end
        end
    end

    % Step 1: Scatter Charge -> Solve Poisson -> Gather E,B -> 3D Boris Push
    [state, grid, stats] = step_pic_push(state, grid, stats, cfg, phys);
    
    % Step 2: Electron-Neutral & Electron-Ion Collisions
    [state, stats] = step_electron_mcc(state, stats, atomic, cfg, phys);
    
    % Step 3: Heavy-Particle Collisions & Charge Exchange/Transfer
    [state, stats] = step_heavy_mcc(state, stats, atomic, cfg, phys);
    
    % Step 4: Electron-Electron Coulomb Self-Scattering
    [state, stats] = step_coulomb_mcc(state, stats, cfg, phys);
    
    % Record Histories
    elec_hist(step) = size(state.e_pos, 1);
    if cfg.N_macro_K > 0
        k_counts = accumarray(state.K_charge + 1, 1, [20, 1])';
        conc_K_hist(step, 1) = cfg.n_K_init * (k_counts(1) / cfg.N_macro_K);
        conc_K_hist(step, 2:20) = k_counts(2:20) * (cfg.plasma_weight / (cfg.Lx * cfg.Ly));
    end
    if cfg.N_macro_Ar > 0
        ar_counts = accumarray(state.Ar_charge + 1, 1, [19, 1])';
        conc_Ar_hist(step, 1) = cfg.n_Ar_init * (ar_counts(1) / cfg.N_macro_Ar);
        conc_Ar_hist(step, 2:19) = ar_counts(2:19) * (cfg.plasma_weight / (cfg.Lx * cfg.Ly));
    end
    
    if mod(step, 1000) == 0
        fprintf('  Step %4d/%d (t = %5.2f ns) | Active e-: %4d | Collected(+): %4d | Lost(-): %4d\n', ...
            step, cfg.n_steps, step*cfg.dt*1e9, elec_hist(step), stats.collected_pos, stats.lost_neg);
    end
end

elapsed = toc;
fprintf('\nCompleted %d PIC-MCC steps in %.2f seconds (%.1f steps/sec)!\n', ...
    cfg.n_steps, elapsed, cfg.n_steps / elapsed);

%% 5. Print Summary & Plot 2D Potential + Species Evolution
plot_sim_results(conc_K_hist, conc_Ar_hist, stats, atomic, cfg, grid, state);

%% ========================================================================
%  LOCAL HELPER: MULTI-HARMONIC LASER PARAMETER CALCULATOR
% =========================================================================
function cfg = configure_laser_specs(cfg, phys)
    E_ion_K = 4.3407; % Potassium 4s first ionization energy [eV]
    
    switch cfg.laser_lambda_nm
        case 1064
            cfg.E_pulse_J = 2.500;  % 2500 mJ/pulse (1064 nm fundamental)
            sigma_N = 1.0e-114;     % 4-photon generalized cross section [cm^8 s^3]
        case 532
            cfg.E_pulse_J = 1.400;  % 1400 mJ/pulse (532 nm 2nd harmonic)
            sigma_N = 2.5e-49;      % 2-photon generalized cross section [cm^4 s]
        case 355
            cfg.E_pulse_J = 0.750;  % 750 mJ/pulse (355 nm 3rd harmonic)
            sigma_N = 6.0e-50;      % 2-photon generalized cross section [cm^4 s]
        otherwise
            error('Invalid cfg.laser_lambda_nm = %g. Allowed inputs: 1064, 532, 355.', cfg.laser_lambda_nm);
    end
    
    % Photon energy h*nu [eV] and minimum photon order N needed to exceed 4.3407 eV
    cfg.h_nu_eV = 1239.84193 / cfg.laser_lambda_nm;
    cfg.n_photons_mpi = ceil(E_ion_K / cfg.h_nu_eV);
    cfg.E_photo_eV = max(0.05, cfg.n_photons_mpi * cfg.h_nu_eV - E_ion_K);
    
    % Photon flux F [photons / (cm^2 * s)] across 10 mm beam
    A_beam_cm2 = pi * (cfg.d_beam * 100 / 2)^2;
    E_photon_J = cfg.h_nu_eV * phys.q_e;
    Flux_cm2_s = (cfg.E_pulse_J / E_photon_J) / (A_beam_cm2 * cfg.tau_laser);
    
    % Multi-photon ionization fraction across pulse: f_ion = 1 - exp(-n_passes * sigma_N * F^N * tau)
    W_rate = sigma_N * (Flux_cm2_s ^ cfg.n_photons_mpi);
    f_ion = 1.0 - exp(-cfg.n_passes * W_rate * cfg.tau_laser);
    
    % Clamp physical plasma density between 1e13 and 0.5*n_K_init so PIC weights remain well-scaled
    cfg.n_plasma_ref = min(max(cfg.n_K_init * f_ion, 1.0e13), 0.5 * cfg.n_K_init);
end