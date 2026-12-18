%% PLOT_SIM_RESULTS Prints PIC-MCC metrics, species population table, and unified 4-panel figure
function plot_sim_results(conc_K_hist, conc_Ar_hist, stats, I_hist, cfg, sim_grid, state)
% All plots are placed inside a single Figure 1:
%   Top row:    [1] 2D Potential/B-Field/e-/Ions  [2] Collision Channels  [3] Species Evolution
%   Bottom row: [4] Smoothed Electron & Ion Current (mA) + Cumulative Charge (pC)

    has_current = isstruct(I_hist) && isfield(I_hist, 'I_e_pos');

    % Live ion counts
    n_K_ions  = sum(state.K_charge > 0);
    n_Ar_ions = sum(state.Ar_charge > 0);
    n_ions_active = n_K_ions + n_Ar_ions;

    fprintf('\n===========================================================================\n');
    fprintf('  2.5D PIC-MCC CHAMBER COLLECTION & COLLISION SUMMARY\n');
    fprintf('===========================================================================\n');
    fprintf('  Electrode (+) Collection  : %d electrons\n', stats.collected_pos);
    fprintf('  Electrode (-) Loss        : %d electrons\n', stats.lost_neg);
    fprintf('  Chamber Wall Loss         : %d electrons\n', stats.lost_wall);
    fprintf('  Active Electrons In-Flight: %d electrons\n', size(state.e_pos, 1));
    fprintf('  Active Ions In-Flight     : %d ions (%d K-ions, %d Ar-ions)\n', ...
        n_ions_active, n_K_ions, n_Ar_ions);
    fprintf('  Ions Neutralized at (-)   : %d ions\n', stats.ions_neutralized);

    % --- Electrical Performance & Extraction Efficiency (Electrons + Ions) ---
    if has_current
        dt = cfg.dt;
        win = min(2000, max(50, floor(cfg.n_steps / 15))); % Synced 4.0 ns window

        Ie_pos_sm   = movmean(I_hist.I_e_pos, win) * 1e3;     % [mA]
        Iion_neg_sm = movmean(I_hist.I_ion_neg, win) * 1e3;   % [mA]

        Q_e_pos_pC   = sum(I_hist.I_e_pos)   * dt * 1e12;     % Total e- charge at (+) [pC]
        Q_ion_neg_pC = sum(I_hist.I_ion_neg) * dt * 1e12;     % Total ion charge at (-) [pC]

        I_avg_e_mA   = mean(I_hist.I_e_pos) * 1e3;            % Average e- current [mA]
        I_avg_ion_mA = mean(I_hist.I_ion_neg) * 1e3;          % Average ion current [mA]
        V_gap        = abs(cfg.V_pos - cfg.V_neg);            % Bias voltage across gap [V]
        P_peak_mW    = max(Ie_pos_sm) * V_gap;                % Peak electrical power [mW]
        E_coll_pJ    = (Q_e_pos_pC * 1e-12) * V_gap * 1e12;   % Total collected e- energy [pJ]

        n_spawned_tot = stats.collected_pos + stats.lost_neg + stats.lost_wall + size(state.e_pos, 1);
        eta_coll_pct  = 100 * stats.collected_pos / max(n_spawned_tot, 1);
        eta_wall_pct  = 100 * stats.lost_wall     / max(n_spawned_tot, 1);

        n_ions_tot    = stats.ions_neutralized + n_ions_active;
        eta_ion_pct   = 100 * stats.ions_neutralized / max(n_ions_tot, 1);

        fprintf('---------------------------------------------------------------------------\n');
        fprintf('  [Electrical Performance & Extraction Efficiency | %.1f ns Avg]\n', win * dt * 1e9);
        fprintf('    e- Current at Anode (+)    : Peak = %.4f mA | Avg = %.4f mA | Final = %.4f mA\n', ...
            max(Ie_pos_sm), I_avg_e_mA, Ie_pos_sm(end));
        fprintf('    Ion Current at Cathode (-) : Peak = %.4f mA | Avg = %.4f mA | Final = %.4f mA\n', ...
            max(Iion_neg_sm), I_avg_ion_mA, Iion_neg_sm(end));
        fprintf('    Total Charge Collected     : e- (+) = %.3f pC | Ion (-) = %.3f pC\n', ...
            Q_e_pos_pC, Q_ion_neg_pC);
        fprintf('    Power & Energy (dV = %.1f V): Peak = %.3f mW | Collected = %.3f pJ\n', ...
            V_gap, P_peak_mW, E_coll_pJ);
        fprintf('    e- Collection Efficiency   : %.2f%% to (+) | %.2f%% Wall Loss | %.2f%% In-Flight\n', ...
            eta_coll_pct, eta_wall_pct, 100 - eta_coll_pct - eta_wall_pct);
        fprintf('    Ion Neutralization Eff.    : %.2f%% at (-) | %.2f%% In-Flight\n', ...
            eta_ion_pct, 100 - eta_ion_pct);
    end

    fprintf('---------------------------------------------------------------------------\n');
    fprintf('  [Electron - K / Ar Collisions]\n');
    fprintf('    e- + K  (El / 4p / High / Ion) : %d / %d / %d / %d\n', ...
        stats.eK_elastic, stats.eK_exc_4p, stats.eK_exc_high, stats.eK_ionization);
    fprintf('    e- + Ar (El / Exc / Ion)       : %d / %d / %d\n', ...
        stats.eAr_elastic, stats.eAr_excitation, stats.eAr_ionization);
    fprintf('  [Heavy-Particle & Coulomb Collisions]\n');
    fprintf('    Elastic (K-K / Ar-Ar / K-Ar)   : %d / %d / %d\n', ...
        stats.KK_elastic, stats.ArAr_elastic, stats.KAr_elastic);
    fprintf('    Charge Exch (K+K / Ar+Ar / Ar+K): %d / %d / %d\n', ...
        stats.Ion_K_CX, stats.Ion_Ar_CX, stats.Ion_ArK_CT);
    fprintf('    e- + e- Coulomb Scattering     : %d\n', stats.ee_Coulomb);
    fprintf('===========================================================================\n');

    %% Final Species Population & Percentage Breakdown Table
    K_names  = [{'K (Neutral)', 'K+'}, arrayfun(@(q) sprintf('K^%d+', q), 2:19, 'UniformOutput', false)];
    Ar_names = [{'Ar (Neutral)', 'Ar+'}, arrayfun(@(q) sprintf('Ar^%d+', q), 2:18, 'UniformOutput', false)];

    final_K  = conc_K_hist(end, :);
    final_Ar = conc_Ar_hist(end, :);
    tot_K    = sum(final_K);
    tot_Ar   = sum(final_Ar);
    tot_all  = tot_K + tot_Ar;

    fprintf('\n===========================================================================\n');
    fprintf('  FINAL SPECIES POPULATION BREAKDOWN (t = %.2f ns)\n', cfg.t_total * 1e9);
    fprintf('===========================================================================\n');
    fprintf('  %-15s | %14s | %12s | %12s\n', 'Species', 'Density (m^-3)', '% of Element', '% of Total');
    fprintf('---------------------------------------------------------------------------\n');

    for q = 1:20
        if final_K(q) > 0
            fprintf('  %-15s | %14.4e | %11.4f%% | %11.4f%%\n', ...
                K_names{q}, final_K(q), 100*final_K(q)/max(tot_K,1), 100*final_K(q)/max(tot_all,1));
        end
    end
    if tot_K > 0 && tot_Ar > 0
        fprintf('---------------------------------------------------------------------------\n');
    end
    for q = 1:19
        if final_Ar(q) > 0
            fprintf('  %-15s | %14.4e | %11.4f%% | %11.4f%%\n', ...
                Ar_names{q}, final_Ar(q), 100*final_Ar(q)/max(tot_Ar,1), 100*final_Ar(q)/max(tot_all,1));
        end
    end
    fprintf('===========================================================================\n\n');

    %% Unified Single Figure (Figure 1: 3 Panels Top, Current Panel Full-Width Bottom)
    t_axis = (1:cfg.n_steps) * cfg.dt * 1e9;

    if has_current
        fig = figure('Color', 'w', 'Theme', 'light', 'Position', [50, 40, 1450, 820]);
        tiledlayout(2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
    else
        fig = figure('Color', 'w', 'Theme', 'light', 'Position', [50, 70, 1450, 480]);
        tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
    end


    % --- Panel 1 (Top Left): 2D Potential + B-Field + Active Electrons & Ions ---
    nexttile(1);
    [~, hc] = contourf(sim_grid.X * 1000, sim_grid.Y * 1000, sim_grid.phi, 35, 'LineColor', 'none');
    set(hc, 'HandleVisibility', 'off'); % <--- KILLS THE UGLY "data1" LEGEND ENTRY
    colormap(gca, 'turbo');
    cb = colorbar;
    cb.Color = 'k';
    hold on;

    h_stream = streamslice(sim_grid.X * 1000, sim_grid.Y * 1000, sim_grid.Bx, sim_grid.By, 1.5);
    set(h_stream, 'Color', [0.15 0.15 0.15], 'LineWidth', 0.8, 'HandleVisibility', 'off');

    plot([cfg.x(sim_grid.i_start), cfg.x(sim_grid.i_end)] * 1000, ...
        [cfg.y(sim_grid.j_neg),   cfg.y(sim_grid.j_neg)] * 1000, 'r-', 'LineWidth', 3.5, 'HandleVisibility', 'off');
    plot([cfg.x(sim_grid.i_start), cfg.x(sim_grid.i_end)] * 1000, ...
        [cfg.y(sim_grid.j_pos),   cfg.y(sim_grid.j_pos)] * 1000, 'b-', 'LineWidth', 3.5, 'HandleVisibility', 'off');

    % Plot Potassium Ions (Subtle cyan dots underneath)
    k_ion_idx = find(state.K_charge > 0);
    if ~isempty(k_ion_idx)
        scatter(state.K_pos(k_ion_idx,1) * 1000, state.K_pos(k_ion_idx,2) * 1000, 3, ...
            [0.0 0.85 0.95], 'filled', 'MarkerFaceAlpha', 0.15, ...
            'MarkerEdgeColor', 'none', 'DisplayName', 'K ions');
    end

    % Plot Argon Ions (Bright magenta dots, if any exist)
    ar_ion_idx = find(state.Ar_charge > 0);
    if ~isempty(ar_ion_idx)
        scatter(state.Ar_pos(ar_ion_idx,1) * 1000, state.Ar_pos(ar_ion_idx,2) * 1000, 14, ...
            [1.0 0.2 0.9], 'filled', 'MarkerFaceAlpha', 0.85, ...
            'MarkerEdgeColor', 'k', 'LineWidth', 0.4, 'DisplayName', 'Ar ions');
    end

    % Plot Active Electrons (Tiny crisp white dots, no thick black outline mush)
    if ~isempty(state.e_pos)
        scatter(state.e_pos(:,1) * 1000, state.e_pos(:,2) * 1000, 3, 'w', ...
            'filled', 'MarkerFaceAlpha', 0.45, 'MarkerEdgeColor', 'none', ...
            'DisplayName', 'e^-');
    end

    hold off;
    xlim([0, cfg.Lx * 1000]);
    ylim([0, cfg.Ly * 1000]);
    xlabel('x (mm)'); ylabel('y (mm)');
    title('2D Potential \phi(x,y), B-Field, e^- & Ions');
    legend('Location', 'northoutside', 'Orientation', 'horizontal', 'FontSize', 8);


    % --- Panel 2 (Top Middle): All Collision Channels ---
    nexttile(2);
    labels = {'e-K El', 'e-K Exc', 'e-K Ion', 'e-Ar El', 'e-Ar Exc', 'e-Ar Ion', ...
              'K-K', 'Ar-Ar', 'K-Ar', 'Ion CX/CT', 'e-e Coul'};
    cats = reordercats(categorical(labels), labels);
    vals = [stats.eK_elastic, stats.eK_exc_4p + stats.eK_exc_high, stats.eK_ionization, ...
            stats.eAr_elastic, stats.eAr_excitation, stats.eAr_ionization, ...
            stats.KK_elastic, stats.ArAr_elastic, stats.KAr_elastic, ...
            stats.Ion_K_CX + stats.Ion_Ar_CX + stats.Ion_ArK_CT, stats.ee_Coulomb];
    bar(cats, vals, 'FaceColor', [0.22 0.55 0.78]);
    set(gca, 'YScale', 'log'); grid on;
    ylabel('Total Collision Events');
    title('PIC-MCC Collision Channels');

    % --- Panel 3 (Top Right): Species Concentration Evolution ---
    nexttile(3);
    hold on;
    for idx = find(max(conc_K_hist, [], 1) > 0)
        plot(t_axis, conc_K_hist(:, idx), '-', 'LineWidth', 2.0, 'DisplayName', K_names{idx});
    end
    for idx = find(max(conc_Ar_hist, [], 1) > 0)
        plot(t_axis, conc_Ar_hist(:, idx), '--', 'LineWidth', 2.0, 'DisplayName', Ar_names{idx});
    end
    hold off; set(gca, 'YScale', 'log'); grid on;
    xlabel('Time (ns)'); ylabel('Species Concentration (m^{-3})');
    title(sprintf('Species Evolution (x_K = %.0f%%, Ar = %.0f%%)', 100*cfg.x_K, 100*cfg.x_Ar));
    legend('Location', 'eastoutside');

    % --- Panel 4 (Bottom Full-Width): Smoothed Electron & Ion Current + Cumulative Charge ---
    if has_current
        ax4 = nexttile(4, [1, 3]); % Span all 3 columns underneath the top row

        % Smooth current over a wide 4 ns window (2000 steps at dt = 2 ps)
        win = min(2000, max(50, floor(cfg.n_steps / 15)));
        Ie_pos_mA   = movmean(I_hist.I_e_pos, win) * 1e3;
        Iion_neg_mA = movmean(I_hist.I_ion_neg, win) * 1e3;

        % Cumulative charge collected [pC]
        Qe_pos_pC   = cumsum(I_hist.I_e_pos)   * cfg.dt * 1e12;
        Qion_neg_pC = cumsum(I_hist.I_ion_neg) * cfg.dt * 1e12;

        yyaxis left;
        hold on;
        plot(t_axis, Ie_pos_mA,   'b-',  'LineWidth', 2.2, 'DisplayName', 'e^- Current at Anode (+) [mA]');
        plot(t_axis, Iion_neg_mA, 'r-',  'LineWidth', 2.2, 'DisplayName', 'Ion Current at Cathode (-) [mA]');
        hold off;
        ylabel('Smoothed Current (mA)');
        ylim([0, max([max(Ie_pos_mA), max(Iion_neg_mA), 1e-3]) * 1.25]);

        yyaxis right;
        hold on;
        plot(t_axis, Qe_pos_pC,   'b--', 'LineWidth', 1.8, 'DisplayName', 'Cumulative e^- Charge at (+) [pC]');
        plot(t_axis, Qion_neg_pC, 'r--', 'LineWidth', 1.8, 'DisplayName', 'Cumulative Ion Charge at (-) [pC]');
        hold off;
        ylabel('Cumulative Collected Charge (pC)');

        ax4.YAxis(1).Color = 'k';
        ax4.YAxis(2).Color = 'k';

        grid on;
        xlabel('Time (ns)');
        title(sprintf('Electrode Current (%.1f ns Avg) & Cumulative Charge  |  %d nm, V_{pos} = %.1f V, M = %.4f A\\cdotm^2', ...
            win * cfg.dt * 1e9, cfg.laser_lambda_nm, cfg.V_pos, cfg.M_dipole));
        legend('Location', 'northwest');
    end

    %% Force Crisp Black Styling on All Elements
    all_axes = findall(fig, 'Type', 'axes');
    set(all_axes, 'XColor', 'k', 'YColor', 'k', 'ZColor', 'k', ...
        'GridColor', [0.15 0.15 0.15], 'GridAlpha', 0.25, 'FontWeight', 'bold');

    all_text = findall(fig, 'Type', 'text');
    set(all_text, 'Color', 'k');

    cb = findall(fig, 'Type', 'colorbar');
    if ~isempty(cb), set(cb, 'Color', 'k'); end

    lgd = findall(fig, 'Type', 'legend');
    if ~isempty(lgd), set(lgd, 'TextColor', 'k', 'Color', 'w', 'EdgeColor', 'k'); end
end
