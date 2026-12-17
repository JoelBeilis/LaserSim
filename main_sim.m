%% main_sim.m
% Full 2.5D Self-Consistent PIC-MCC Solver for K / Ar Plasma Mixtures
% Couples:
%   1. build_poisson_A_BC.m (Sparse 2D Poisson Solver on Sizable Mesh)
%   2. Bilinear Cloud-in-Cell (CIC) Scatter/Gather & 3D Boris Pusher (step_pic_push.m)
%   3. Multi-Harmonic Nd:YAG Photoionization (1064 / 532 / 355 nm) + Lennon et al. MCC
%   4. Heavy-Particle Elastic & Charge Exchange/Transfer (step_heavy_mcc.m)
%   5. e- + e- Coulomb Thermalization (step_coulomb_mcc.m)

clear; clc; close all;
rng('shuffle');
tic;

scriptDir = fileparts(mfilename('fullpath'));
if ~isempty(scriptDir)
    cd(scriptDir);
    addpath(scriptDir);
end

%% 1. Load Physical Constants & User Simulation Parameters
[phys, cfg, grid] = sim_config();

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
    'collected_pos', 0, 'lost_neg', 0, 'lost_wall', 0, 'ions_neutralized', 0, ...
    'I_e_pos', 0, 'I_e_neg', 0, 'I_ion_pos', 0, 'I_ion_neg', 0);

conc_K_hist = zeros(cfg.n_steps, 20);
conc_Ar_hist = zeros(cfg.n_steps, 19);
elec_hist = zeros(cfg.n_steps, 1);
% Pre-allocate time-resolved current histories [A]
I_e_pos_hist   = zeros(cfg.n_steps, 1);
I_e_neg_hist   = zeros(cfg.n_steps, 1);
I_ion_pos_hist = zeros(cfg.n_steps, 1);
I_ion_neg_hist = zeros(cfg.n_steps, 1);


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

    % Record time-resolved currents [A]
    I_e_pos_hist(step)   = stats.I_e_pos;
    I_e_neg_hist(step)   = stats.I_e_neg;
    I_ion_pos_hist(step) = stats.I_ion_pos;
    I_ion_neg_hist(step) = stats.I_ion_neg;
    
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

%% 5. Print Summary, Plot 2D Potential & Save Run Folder
I_hist.I_e_pos   = I_e_pos_hist;
I_hist.I_e_neg   = I_e_neg_hist;
I_hist.I_ion_pos = I_ion_pos_hist;
I_hist.I_ion_neg = I_ion_neg_hist;

plot_sim_results(conc_K_hist, conc_Ar_hist, stats, I_hist, cfg, grid, state);
% comment out line below to stop saving sim to personal computer
save_sim_results(scriptDir, cfg, phys, stats, conc_K_hist, conc_Ar_hist, elec_hist, state, elapsed, I_hist);
