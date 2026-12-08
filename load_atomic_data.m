%% LOAD_ATOMIC_DATA Loads K & Ar parameters 
function atomic = load_atomic_data(V_accel)

    % --- Potassium Parameters (K I - XIX) ---
    % pages 1297–1298
    lennon_K = struct();
    lennon_K(1).name = 'K I'; lennon_K(1).I = 4.3;
    lennon_K(1).params1 = [4.3, 0.373, 2.712, -0.349, -5.253, 2.871, 0.0];
    lennon_K(1).E_split = 5.07 * 4.3;
    lennon_K(1).params2 = [15.0, 3.949, 7.061, -16.340, 8.118, 1.257, 0.0];

    table1_K = {
        'K II',   31.8,   2.456,  -0.404,   2.714,  -1.855,   0.239, 0.0;
        'K III',  45.8,   1.662,  -0.277,  -0.040,   0.288,   0.0,   0.0;
        'K IV',   60.9,   2.086,   1.077,  -2.172,   0.809,   0.0,   0.0;
        'K V',    82.7,   1.755,  -0.270,  -0.347,   0.772,   0.0,   0.0;
        'K VI',  100.0,   1.249,  -0.174,  -0.575,   1.032,   0.0,   0.0;
        'K VII', 117.6,   0.960,  -0.249,  -0.326,   0.687,   0.0,   0.0;
        'K VIII',154.9,   1.008,   0.203,  -0.243,   0.099,   0.0,   0.0;
        'K IX',  175.8,   0.907,   0.105,   0.147,  -0.073,  -0.001, 0.0;
        'K X',   503.4,   1.158,  -0.357,  -0.776,   3.512,   0.0,   0.0;
        'K XI',  564.1,   2.794,   0.469, -12.940,  26.260, -13.430, 0.0;
        'K XII', 629.1,   2.019,  -1.320,   1.700,   0.0,     0.0,   0.0;
        'K XIII',714.0,   0.785,   1.709, -10.850,  41.500, -58.050, 30.720;
        'K XIV', 787.1,   1.066,   0.442,   0.475,  -2.961,   4.470, 0.0;
        'K XV',  861.8,   1.200,  -0.652,   1.299,   0.0,     0.0,   0.0;
        'K XVI', 968.0,   0.668,   0.120,   0.197,  -0.178,   0.0,   0.0;
        'K XVII',1034.0,  0.336,   0.080,   0.143,  -0.731,   1.336, -0.785;
        'K XVIII',4611.0, 0.796,  -0.500,   0.884,   0.0,     0.0,   0.0;
        'K XIX', 4933.9,  0.400,   0.0,     0.0,     0.0,     0.0,   0.0;
    };
    for idx = 1:size(table1_K, 1)
        q_idx = idx + 1;
        lennon_K(q_idx).name = table1_K{idx, 1}; lennon_K(q_idx).I = table1_K{idx, 2};
        lennon_K(q_idx).params1 = [table1_K{idx, 2:8}]; lennon_K(q_idx).E_split = inf; lennon_K(q_idx).params2 = [];
    end

    % --- Argon Parameters (Ar I - XVIII) ---
    % pages 1296–1297
    lennon_Ar = struct();
    lennon_Ar(1).name = 'Ar I'; lennon_Ar(1).I = 15.8;
    lennon_Ar(1).params1 = [15.8, 2.532, -2.672, 2.543, -0.769, 0.008, 0.006];
    lennon_Ar(1).E_split = 4.13 * 15.8;
    lennon_Ar(1).params2 = [15.8, 4.337, 3.092, -21.253, 14.626, 0.018, 0.031];

    lennon_Ar(2).name = 'Ar II';  lennon_Ar(2).I = 27.4;  lennon_Ar(2).params1 = [27.4, 2.896, -4.447, 0.777, 2.867, 0.072, 0.0]; lennon_Ar(2).E_split = inf; lennon_Ar(2).params2 = [];
    lennon_Ar(3).name = 'Ar III'; lennon_Ar(3).I = 40.7;  lennon_Ar(3).params1 = [40.7, 2.086, 1.077, -2.172, 0.809, 0.0, 0.0]; lennon_Ar(3).E_split = inf; lennon_Ar(3).params2 = [];
    lennon_Ar(4).name = 'Ar IV';  lennon_Ar(4).I = 52.3;  lennon_Ar(4).params1 = [52.3, 11.050, -1.180, 1.186, -30.790, 36.620, -15.420]; lennon_Ar(4).E_split = inf; lennon_Ar(4).params2 = [];
    lennon_Ar(5).name = 'Ar V';   lennon_Ar(5).I = 75.0;  lennon_Ar(5).params1 = [75.0, 1.574, 0.722, -2.687, 1.856, 0.0, 0.0]; lennon_Ar(5).E_split = 2.93 * 75.0; lennon_Ar(5).params2 = [126.0, 2.798, 4.114, -3.103, 0.438, 0.0, 0.0];
    lennon_Ar(6).name = 'Ar VI';  lennon_Ar(6).I = 91.0;  lennon_Ar(6).params1 = [91.0, 1.170, 0.843, -2.877, 1.958, 0.0, 0.0]; lennon_Ar(6).E_split = 2.53 * 91.0; lennon_Ar(6).params2 = [200.0, 3.771, 16.163, -34.952, 20.853, 0.0, 0.0];
    lennon_Ar(7).name = 'Ar VII'; lennon_Ar(7).I = 124.3; lennon_Ar(7).params1 = [124.3, 0.223, 0.968, -0.306, -0.005, 0.018, 0.017]; lennon_Ar(7).E_split = 1.93 * 124.3; lennon_Ar(7).params2 = [220.0, 3.739, 6.817, 13.665, 7.357, -0.117, -0.139];

    table1_Ar_high = {
        'Ar VIII', 143.5,  0.907,  0.105,   0.147,  -0.073,  -0.001, 0.0;
        'Ar IX',   422.5,  1.158, -0.357,  -0.776,   3.512,   0.0,   0.0;
        'Ar X',    478.7,  2.794,  0.469, -12.940,  26.260, -13.430, 0.0;
        'Ar XI',   539.0,  2.019, -1.320,   1.700,   0.0,     0.0,   0.0;
        'Ar XII',  618.2,  0.785,  1.709, -10.850,  41.500, -58.050, 30.720;
        'Ar XIII', 686.1,  1.066,  0.442,   0.475,  -2.961,   4.470, 0.0;
        'Ar XIV',  755.7,  1.200, -0.652,   1.299,   0.0,     0.0,   0.0;
        'Ar XV',   854.8,  0.668,  0.120,   0.197,  -0.178,   0.0,   0.0;
        'Ar XVI',  918.0,  0.336,  0.080,   0.143,  -0.731,   1.336, -0.785;
        'Ar XVII',4120.8,  0.796, -0.500,   0.884,   0.0,     0.0,   0.0;
        'Ar XVIII',4426.1, 0.400,  0.0,     0.0,     0.0,     0.0,   0.0;
    };
    for idx = 1:size(table1_Ar_high, 1)
        q_idx = idx + 7;
        lennon_Ar(q_idx).name = table1_Ar_high{idx, 1}; lennon_Ar(q_idx).I = table1_Ar_high{idx, 2};
        lennon_Ar(q_idx).params1 = [table1_Ar_high{idx, 2:8}]; lennon_Ar(q_idx).E_split = inf; lennon_Ar(q_idx).params2 = [];
    end

    E_max_lut = max(V_accel + 5.0, 20000.0);
    N_lut = 20001;
    atomic.N_lut  = N_lut;
    atomic.dE_lut = E_max_lut / (N_lut - 1);
    E_lut = linspace(0, E_max_lut, N_lut)';

    atomic.sig_ion_K_lut = zeros(N_lut, 20);
    atomic.I_K_vec = zeros(20, 1);
    for q = 1:19
        atomic.sig_ion_K_lut(:, q) = eval_lennon_sigma(E_lut, lennon_K(q));
        atomic.I_K_vec(q) = lennon_K(q).I;
    end

    atomic.sig_ion_Ar_lut = zeros(N_lut, 19);
    atomic.I_Ar_vec = zeros(19, 1);
    for q = 1:18
        atomic.sig_ion_Ar_lut(:, q) = eval_lennon_sigma(E_lut, lennon_Ar(q));
        atomic.I_Ar_vec(q) = lennon_Ar(q).I;
    end

    % Low-energy elastic & excitation tables
    E_K_tab = [0.0, 0.5, 1.0, 1.61, 2.0,  2.61, 3.0,  4.3,  7.0,   20.0,  50.0,  100.0, 1000.0, E_max_lut];
    sig_K_el = [400, 280, 235, 210,  195,  175,  165,  140,  47.70, 17.60, 12.00, 4.41,  0.45,   0.05] * 1e-20;
    sig_K_4p = [0,   0,   0,   0,    15.0, 32.0, 40.0, 48.0, 50.30, 45.90, 26.00, 17.40, 1.90,   0.18] * 1e-20;
    sig_K_high = [0,   0,   0,   0,    0,    0,    3.0,  11.0, 19.96, 8.96,  4.50,  1.70,  0.20,   0.02] * 1e-20;

    E_Ar_tab = [0.0,  0.3,  1.0,  5.0,  11.55, 15.8, 30.0, 50.0, 100.0, 1000.0, E_max_lut];
    sig_Ar_el = [8.0,  0.15, 1.5,  8.5,  14.0,  12.5, 8.2,  5.8,  3.5,   0.40,   0.04] * 1e-20;
    sig_Ar_exc = [0.0,  0.0,  0.0,  0.0,  0.0,   0.35, 1.4,  1.2,  0.8,   0.10,   0.01] * 1e-20;

    atomic.sig_el_K_lut = interp1(E_K_tab,  sig_K_el,   E_lut, 'linear');
    atomic.sig_4p_K_lut = interp1(E_K_tab,  sig_K_4p,   E_lut, 'linear');
    atomic.sig_hi_K_lut = interp1(E_K_tab,  sig_K_high, E_lut, 'linear');
    atomic.sig_el_Ar_lut = interp1(E_Ar_tab, sig_Ar_el,  E_lut, 'linear');
    atomic.sig_ex_Ar_lut = interp1(E_Ar_tab, sig_Ar_exc, E_lut, 'linear');

    % Heavy-particle cross sections [m^2]
    d_K = 5.50e-10; d_Ar = 3.66e-10;
    atomic.sig_KK_el = pi * d_K^2;
    atomic.sig_ArAr_el = pi * d_Ar^2;
    atomic.sig_KAr_el = pi * ((d_K + d_Ar)/2)^2;
    atomic.sig_CX_KK = 2.5e-18;
    atomic.sig_CX_ArAr = 5.0e-19;
    atomic.sig_CT_ArK = 1.2e-18;

    % Keep raw structs and function handle for plotting
    atomic.lennon_K = lennon_K;
    atomic.lennon_Ar = lennon_Ar;
    atomic.eval_sigma = @eval_lennon_sigma;
end

%% Calculates the electron-impact ionization cross section
% Analytical Cross-Section Equation: Introduced in Section 2 pages 1286–1287
function sigma_m2 = eval_lennon_sigma(E, sp)
    sigma_m2 = zeros(size(E));
    for k = 1:numel(E)
        Ek = E(k);
        if Ek <= sp.I, continue; end
        if Ek > sp.E_split && ~isempty(sp.params2), p = sp.params2; else, p = sp.params1; end
        I_val = p(1); A = p(2); B = p(3:7);
        if Ek <= I_val, continue; end
        u = 1.0 - (I_val / Ek);
        term_sum = B(1)*u + B(2)*u^2 + B(3)*u^3 + B(4)*u^4 + B(5)*u^5;
        sigma_m2(k) = max(0.0, (1.0 / (I_val * Ek)) * (A * log(Ek / I_val) + term_sum) * 1e-17);
    end
end