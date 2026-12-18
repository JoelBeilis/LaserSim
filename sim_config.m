function [phys, cfg, grid] = sim_config()
% SIM_CONFIG Central file for physical constants and user-tunable simulation parameters
% Edit ONLY this file when sweeping laser wavelength, bias voltage, magnet, or runtime.

    %% 1. Fundamental Physical Constants (SI Units)
    phys.q_e   = 1.60217663e-19;     % Elementary charge [C]
    phys.m_e   = 9.10938370e-31;     % Electron mass [kg]
    phys.amu   = 1.66053907e-27;     % Atomic mass unit [kg]
    phys.m_K   = 39.0983 * phys.amu; % Potassium atomic mass [kg]
    phys.m_Ar  = 39.9480 * phys.amu; % Argon atomic mass [kg]
    phys.k_B   = 1.380649e-23;       % Boltzmann constant [J/K]
    phys.eps_0 = 8.85418781e-12;     % Vacuum electric permittivity [F/m]
    phys.mu_0  = 4 * pi * 1e-7;      % Vacuum magnetic permeability [H/m]

    %% 2. User-Tunable Run Settings (EDIT THESE BETWEEN RUNS)
    cfg.laser_lambda_nm = 355;      % Laser wavelength [nm]: Allowed = 1064, 532, 355
    cfg.n_passes        = 500;      % Number of multi-pass cavity reflections
    cfg.x_K             = 0.80;     % Potassium mole fraction (0 <= x_K <= 1)
    cfg.T_gas           = 673.15;   % Neutral gas temperature [K] (673.15 K = 400 C)
    cfg.V_neg           = -30.0;    % Cathode (-) electrode bias [V]
    cfg.V_pos           = 100.0;    % Collector (+) electrode bias [V]
    cfg.M_dipole        = 0.008;    % External magnet dipole moment [A*m^2]
    cfg.t_total         = 100.0e-9; % Total simulation duration [s] (80 ns)

    %% 3. Fixed Gas, Laser Geometry & Chamber Dimensions
    cfg.x_Ar          = 1.0 - cfg.x_K;            % Argon mole fraction 
    cfg.n_total_init  = 2.5e19;                   % Total initial neutral gas density [m^-3]
    cfg.n_K_init      = cfg.x_K  * cfg.n_total_init; % Initial neutral K density [m^-3]
    cfg.n_Ar_init     = cfg.x_Ar * cfg.n_total_init; % Initial neutral Ar density [m^-3]

    cfg.tau_laser     = 10.0e-9;    % Laser pulse duration [s] (10 ns)
    cfg.d_beam        = 0.010;      % Laser beam diameter [m] (10 mm)
    cfg.y_beam_center = 0.020;      % Laser beam vertical centerline [m] (20 mm)

    % Compute wavelength-specific pulse energy, MPI order, photoelectron energy & plasma density
    cfg = configure_laser_specs(cfg, phys);

    % 2D Cartesian Mesh (80 mm x 40 mm, h = 0.5 mm -> 13,041 nodes)
    cfg.Lx = 0.08;                  % Chamber horizontal length [m]
    cfg.Ly = 0.04;                  % Chamber vertical height [m]
    cfg.Lz = 0.04;                  % Electrode depth [m] (e.g., 40 mm into the page; set to 1.0 for A/m)
    cfg.Nx = 161;                   % Number of horizontal grid nodes [-]
    cfg.Ny = 81;                    % Number of vertical grid nodes [-]
    cfg.h  = cfg.Lx / (cfg.Nx - 1); % Uniform grid cell size [m] (0.5 mm)
    cfg.x  = linspace(0, cfg.Lx, cfg.Nx); % Horizontal coordinate vector [m]
    cfg.y  = linspace(0, cfg.Ly, cfg.Ny); % Vertical coordinate vector [m]
    [grid.X, grid.Y] = meshgrid(cfg.x, cfg.y); % 2D meshgrid coordinates [m]

    % Magnet Coordinates
    cfg.x_mag = cfg.Lx / 2;         % Magnet horizontal position [m] (centered at 40 mm)
    cfg.y_mag = -0.010;             % Magnet vertical standoff below bottom wall [m] (-10 mm)

    %% 4. Macroparticle Weighting & Time-Stepping Controls
    cfg.N_macro_tot    = 30000;                                % Total heavy-particle macroparticles [-]
    cfg.N_macro_K      = round(cfg.x_K * cfg.N_macro_tot);     % Potassium macroparticles [-]
    cfg.N_macro_Ar     = cfg.N_macro_tot - cfg.N_macro_K;      % Argon macroparticles [-]

    cfg.N_laser_pairs  = 5000;                                 % Photoelectron/ion pairs spawned [-]
    beam_vol           = 0.040 * cfg.d_beam * 1.0;             % Active laser volume [m^3]
    cfg.plasma_weight  = (cfg.n_plasma_ref * beam_vol) / cfg.N_laser_pairs; % Physical particles per macroparticle [-]
    cfg.n_e_beam       = cfg.n_plasma_ref;                     % Reference plasma density [m^-3]

    cfg.dt             = 2.0e-12;                              % PIC-MCC time step [s] (2 ps)
    cfg.n_steps        = round(cfg.t_total / cfg.dt);          % Total simulation steps [-]
    cfg.laser_steps    = round(cfg.tau_laser / cfg.dt);        % Steps while laser is active [-]
    cfg.pairs_per_step = cfg.N_laser_pairs / cfg.laser_steps;  % Average pairs spawned per step [-]
end

%% ========================================================================
%  LOCAL HELPER: MULTI-HARMONIC LASER PARAMETER CALCULATOR
% =========================================================================
function cfg = configure_laser_specs(cfg, phys)
    E_ion_K = 4.3407; % Potassium 4s first ionization energy [eV]

    switch cfg.laser_lambda_nm
        case 1064
            cfg.E_pulse_J = 2.500;       % Pulse energy [J] (2500 mJ at 1064 nm)
            sigma_N       = 1.0e-114;    % 4-photon generalized cross section [cm^8 s^3]
        case 532
            cfg.E_pulse_J = 1.400;       % Pulse energy [J] (1400 mJ at 532 nm)
            sigma_N       = 2.5e-49;     % 2-photon generalized cross section [cm^4 s]
        case 355
            cfg.E_pulse_J = 0.750;       % Pulse energy [J] (750 mJ at 355 nm)
            sigma_N       = 6.0e-50;     % 2-photon generalized cross section [cm^4 s]
        otherwise
            error('Invalid cfg.laser_lambda_nm = %g. Allowed inputs: 1064, 532, 355.', cfg.laser_lambda_nm);
    end

    % Photon energy h*nu [eV] and minimum photon order N needed to exceed 4.3407 eV
    cfg.h_nu_eV       = 1239.84193 / cfg.laser_lambda_nm;                     % Photon energy [eV]
    cfg.n_photons_mpi = ceil(E_ion_K / cfg.h_nu_eV);                          % Multiphoton order [-]
    cfg.E_photo_eV    = max(0.05, cfg.n_photons_mpi * cfg.h_nu_eV - E_ion_K); % Excess photoelectron energy [eV]

    % Photon flux F [photons / (cm^2 * s)] across 10 mm beam
    A_beam_cm2 = pi * (cfg.d_beam * 100 / 2)^2;                               % Beam cross-sectional area [cm^2]
    E_photon_J = cfg.h_nu_eV * phys.q_e;                                      % Single photon energy [J]
    Flux_cm2_s = (cfg.E_pulse_J / E_photon_J) / (A_beam_cm2 * cfg.tau_laser); % Photon flux [cm^-2 s^-1]

    % Multi-photon ionization fraction across pulse: f_ion = 1 - exp(-n_passes * sigma_N * F^N * tau)
    W_rate = sigma_N * (Flux_cm2_s ^ cfg.n_photons_mpi);                      % Ionization rate [s^-1]
    f_ion  = 1.0 - exp(-cfg.n_passes * W_rate * cfg.tau_laser);               % Ionized fraction [-]

    % Clamp physical plasma density between 1e13 and 0.5*n_K_init so PIC weights stay well-scaled
    cfg.n_plasma_ref = min(max(cfg.n_K_init * f_ion, 1.0e13), 0.5 * cfg.n_K_init); % Reference plasma density [m^-3]
end