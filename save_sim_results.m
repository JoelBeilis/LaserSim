function run_dir = save_sim_results(scriptDir, cfg, phys, stats, conc_K_hist, conc_Ar_hist, elec_hist, state, elapsed, I_hist)
% SAVE_SIM_RESULTS Exports plots, complete text summary, and .mat workspace data
% Creates a timestamped folder inside Sim_Results/ and saves:
%   1. plots.png / plots.fig       - 3-panel diagnostic figure (300 DPI + editable)
%   2. currents.png / currents.fig - Electrode current plot (if I_hist is passed & open)
%   3. summary_report.txt          - Full configuration, currents, collisions, and species table
%   4. sim_data.mat                - All simulation structs and time histories

    if nargin < 10
        I_hist = []; % Optional for backwards compatibility
    end

    %% 1. Create Timestamped Run Output Directory
    run_timestamp   = datestr(now, 'yyyy-mm-dd_HHMMSS'); % Current date and time stamp [YYYY-MM-DD_HHMMSS]
    run_folder_name = sprintf('Run_%s_%dnm_%.0fK_%.0fns', ...
        run_timestamp, cfg.laser_lambda_nm, cfg.T_gas, cfg.t_total * 1e9); % Descriptive folder name

    results_root = fullfile(scriptDir, 'Sim_Results');     % Parent results directory
    run_dir      = fullfile(results_root, run_folder_name); % Unique folder for this run
    if ~exist(run_dir, 'dir')
        mkdir(run_dir);
    end

    %% 2. Save High-Resolution Plot Images (.png) and Editable Figures (.fig)
    all_figs = findall(0, 'Type', 'figure');
    all_figs = flipud(all_figs); % Order from oldest (main 3-panel) to newest (currents)

    if ~isempty(all_figs)
        exportgraphics(all_figs(1), fullfile(run_dir, 'plots.png'), 'Resolution', 300);
        savefig(all_figs(1), fullfile(run_dir, 'plots.fig'));
    end
    if numel(all_figs) >= 2 && isstruct(I_hist) && isfield(I_hist, 'I_e_pos')
        exportgraphics(all_figs(2), fullfile(run_dir, 'currents.png'), 'Resolution', 300);
        savefig(all_figs(2), fullfile(run_dir, 'currents.fig'));
    end

    %% 3. Write Complete Configuration, Currents, Collision Summary & Species Table to Text File
    fid = fopen(fullfile(run_dir, 'summary_report.txt'), 'w');

    % Header & Laser Configuration
    fprintf(fid, '===========================================================================\n');
    fprintf(fid, '  SIMULATION CONFIGURATION & SUMMARY\n');
    fprintf(fid, '===========================================================================\n');
    fprintf(fid, '  Laser: %d nm | %.2f J/pulse | %d-photon MPI | E_e0 = %.2f eV | n_plasma = %.2e m^-3\n', ...
        cfg.laser_lambda_nm, cfg.E_pulse_J, cfg.n_photons_mpi, cfg.E_photo_eV, cfg.n_plasma_ref);
    fprintf(fid, '  Gas Temp: %.2f K (%.1f C) | x_K: %.2f | dt: %.1e s | t_total: %.1f ns | Elapsed: %.2f s\n', ...
        cfg.T_gas, cfg.T_gas - 273.15, cfg.x_K, cfg.dt, cfg.t_total * 1e9, elapsed);
    fprintf(fid, '  Bias & Magnet: V_neg = %.1f V | V_pos = %.1f V | M_dipole = %.4f A*m^2 | n_passes = %d\n', ...
        cfg.V_neg, cfg.V_pos, cfg.M_dipole, cfg.n_passes);

    % Chamber Collection & Collision Tallies
    fprintf(fid, '---------------------------------------------------------------------------\n');
    fprintf(fid, '  2.5D PIC-MCC CHAMBER COLLECTION & COLLISION SUMMARY\n');
    fprintf(fid, '---------------------------------------------------------------------------\n');
    fprintf(fid, '  Electrode (+) Collection  : %d electrons\n', stats.collected_pos);
    fprintf(fid, '  Electrode (-) Loss        : %d electrons\n', stats.lost_neg);
    fprintf(fid, '  Chamber Wall Loss         : %d electrons\n', stats.lost_wall);
    fprintf(fid, '  Active Electrons In-Flight: %d electrons\n', size(state.e_pos, 1));
    fprintf(fid, '  Ions Neutralized at (-)   : %d ions\n', stats.ions_neutralized);

    % Optional Electrode Current Summary
    if isstruct(I_hist) && isfield(I_hist, 'I_e_pos')
        win = min(100, max(1, floor(cfg.n_steps / 20)));
        Ie_pos_sm   = movmean(I_hist.I_e_pos, win) * 1e3;
        Iion_neg_sm = movmean(I_hist.I_ion_neg, win) * 1e3;
        fprintf(fid, '---------------------------------------------------------------------------\n');
        fprintf(fid, '  [Electrode Currents - %.0f-step Moving Average]\n', win);
        fprintf(fid, '    e- Current at Anode (+)    : Peak = %.4f mA | Final = %.4f mA\n', ...
            max(Ie_pos_sm), Ie_pos_sm(end));
        fprintf(fid, '    Ion Current at Cathode (-) : Peak = %.4f mA | Final = %.4f mA\n', ...
            max(Iion_neg_sm), Iion_neg_sm(end));
    end

    fprintf(fid, '---------------------------------------------------------------------------\n');
    fprintf(fid, '  [Electron - K / Ar Collisions]\n');
    fprintf(fid, '    e- + K  (El / 4p / High / Ion) : %d / %d / %d / %d\n', ...
        stats.eK_elastic, stats.eK_exc_4p, stats.eK_exc_high, stats.eK_ionization);
    fprintf(fid, '    e- + Ar (El / Exc / Ion)       : %d / %d / %d\n', ...
        stats.eAr_elastic, stats.eAr_excitation, stats.eAr_ionization);
    fprintf(fid, '  [Heavy-Particle & Coulomb Collisions]\n');
    fprintf(fid, '    Elastic (K-K / Ar-Ar / K-Ar)   : %d / %d / %d\n', ...
        stats.KK_elastic, stats.ArAr_elastic, stats.KAr_elastic);
    fprintf(fid, '    Charge Exch (K+K / Ar+Ar / Ar+K): %d / %d / %d\n', ...
        stats.Ion_K_CX, stats.Ion_Ar_CX, stats.Ion_ArK_CT);
    fprintf(fid, '    e- + e- Coulomb Scattering     : %d\n', stats.ee_Coulomb);

    % Final Species Population Breakdown Table
    K_names  = [{'K (Neutral)', 'K+'}, arrayfun(@(q) sprintf('K^%d+', q), 2:19, 'UniformOutput', false)];
    Ar_names = [{'Ar (Neutral)', 'Ar+'}, arrayfun(@(q) sprintf('Ar^%d+', q), 2:18, 'UniformOutput', false)];
    final_K  = conc_K_hist(end, :);   % Final potassium species densities [m^-3]
    final_Ar = conc_Ar_hist(end, :);  % Final argon species densities [m^-3]
    tot_K    = sum(final_K);          % Total potassium density [m^-3]
    tot_Ar   = sum(final_Ar);         % Total argon density [m^-3]
    tot_all  = tot_K + tot_Ar;        % Total gas + plasma density [m^-3]

    fprintf(fid, '===========================================================================\n');
    fprintf(fid, '  FINAL SPECIES POPULATION BREAKDOWN (t = %.2f ns)\n', cfg.t_total * 1e9);
    fprintf(fid, '===========================================================================\n');
    fprintf(fid, '  %-15s | %14s | %12s | %12s\n', 'Species', 'Density (m^-3)', '% of Element', '% of Total');
    fprintf(fid, '---------------------------------------------------------------------------\n');
    for q = 1:20
        if final_K(q) > 0
            fprintf(fid, '  %-15s | %14.4e | %11.4f%% | %11.4f%%\n', ...
                K_names{q}, final_K(q), 100*final_K(q)/max(tot_K, 1), 100*final_K(q)/max(tot_all, 1));
        end
    end
    if tot_K > 0 && tot_Ar > 0
        fprintf(fid, '---------------------------------------------------------------------------\n');
    end
    for q = 1:19
        if final_Ar(q) > 0
            fprintf(fid, '  %-15s | %14.4e | %11.4f%% | %11.4f%%\n', ...
                Ar_names{q}, final_Ar(q), 100*final_Ar(q)/max(tot_Ar, 1), 100*final_Ar(q)/max(tot_all, 1));
        end
    end
    fprintf(fid, '===========================================================================\n');
    fclose(fid);

    %% 4. Save Simulation Workspace Data (.mat)
    save(fullfile(run_dir, 'sim_data.mat'), ...
        'cfg', 'phys', 'stats', 'conc_K_hist', 'conc_Ar_hist', 'elec_hist', 'I_hist', 'state', 'elapsed');

    fprintf('\nAll results saved to:\n  %s\n', run_dir);
end
