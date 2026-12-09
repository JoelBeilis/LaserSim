%% PLOT_SIM_RESULTS Prints PIC-MCC metrics, species population table, and 2D field + species plots
function plot_sim_results(conc_K_hist, conc_Ar_hist, stats, atomic, cfg, sim_grid, state)
    fprintf('\n===========================================================================\n');
    fprintf('  2.5D PIC-MCC CHAMBER COLLECTION & COLLISION SUMMARY\n');
    fprintf('===========================================================================\n');
    fprintf('  Electrode (+) Collection  : %d electrons\n', stats.collected_pos);
    fprintf('  Electrode (-) Loss        : %d electrons\n', stats.lost_neg);
    fprintf('  Chamber Wall Loss         : %d electrons\n', stats.lost_wall);
    fprintf('  Active Electrons In-Flight: %d electrons\n', size(state.e_pos, 1));
    fprintf('  Ions Neutralized at (-)   : %d ions\n', stats.ions_neutralized);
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

    final_K = conc_K_hist(end, :);
    final_Ar = conc_Ar_hist(end, :);
    tot_K = sum(final_K);
    tot_Ar = sum(final_Ar);
    tot_all = tot_K + tot_Ar;

    fprintf('\n===========================================================================\n');
    fprintf('  FINAL SPECIES POPULATION BREAKDOWN (t = %.2f ns)\n', cfg.t_total * 1e9);
    fprintf('===========================================================================\n');
    fprintf('  %-15s | %14s | %12s | %12s\n', 'Species', 'Density (m^-3)', '% of Element', '% of Total');
    fprintf('---------------------------------------------------------------------------\n');

    % Potassium species (only print states with > 0 population)
    for q = 1:20
        if final_K(q) > 0
            pct_elem = 100 * final_K(q) / max(tot_K, 1);
            pct_tot  = 100 * final_K(q) / max(tot_all, 1);
            fprintf('  %-15s | %14.4e | %11.4f%% | %11.4f%%\n', ...
                K_names{q}, final_K(q), pct_elem, pct_tot);
        end
    end

    if tot_K > 0 && tot_Ar > 0
        fprintf('---------------------------------------------------------------------------\n');
    end

    % Argon species (only print states with > 0 population)
    for q = 1:19
        if final_Ar(q) > 0
            pct_elem = 100 * final_Ar(q) / max(tot_Ar, 1);
            pct_tot = 100 * final_Ar(q) / max(tot_all, 1);
            fprintf('  %-15s | %14.4e | %11.4f%% | %11.4f%%\n', ...
                Ar_names{q}, final_Ar(q), pct_elem, pct_tot);
        end
    end
    fprintf('===========================================================================\n\n');

    %% 3-Panel Diagnostic Figure
    figure('Color', 'w', 'Position', [50, 70, 1450, 480]);

    % Panel 1: 2D Electrostatic Potential + Magnetic Field + Active Electrons
    subplot(1, 3, 1);
    contourf(sim_grid.X * 1000, sim_grid.Y * 1000, sim_grid.phi, 35, 'LineColor', 'none');
    colormap(gca, 'turbo'); colorbar; hold on;
    streamslice(sim_grid.X * 1000, sim_grid.Y * 1000, sim_grid.Bx, sim_grid.By, 1.5);
    plot([cfg.x(sim_grid.i_start), cfg.x(sim_grid.i_end)]*1000, [cfg.y(sim_grid.j_neg), cfg.y(sim_grid.j_neg)]*1000, 'r-', 'LineWidth', 3.5);
    plot([cfg.x(sim_grid.i_start), cfg.x(sim_grid.i_end)]*1000, [cfg.y(sim_grid.j_pos), cfg.y(sim_grid.j_pos)]*1000, 'b-', 'LineWidth', 3.5);
    if ~isempty(state.e_pos)
        plot(state.e_pos(:,1)*1000, state.e_pos(:,2)*1000, 'w.', 'MarkerSize', 4);
    end
    hold off;
    xlabel('x (mm)'); ylabel('y (mm)');
    title('2D Potential \phi(x,y), B-Field & Active e^-');

    % Panel 2: All Collision Channels
    subplot(1, 3, 2);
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

    % Panel 3: Species Concentration Evolution
    subplot(1, 3, 3);
    t_axis = (1:cfg.n_steps) * cfg.dt * 1e9;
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

    % Apply to all axes in the figure at the end of plot_sim_results.m:
    all_axes = findall(gcf, 'Type', 'axes');
    set(all_axes, 'XColor', 'k', 'YColor', 'k', 'ZColor', 'k', ...
        'GridColor', [0.15 0.15 0.15], 'GridAlpha', 0.25, 'FontWeight', 'bold');

    all_text = findall(gcf, 'Type', 'text');
    set(all_text, 'Color', 'k');

    cb = findall(gcf, 'Type', 'colorbar');
    set(cb, 'Color', 'k');

    lgd = findall(gcf, 'Type', 'legend');
    set(lgd, 'TextColor', 'k', 'Color', 'w', 'EdgeColor', 'k');

end