function plot_sim_results(conc_K_hist, conc_Ar_hist, stats, atomic, cfg)
% PLOT_SIM_RESULTS Prints collision/species tables and generates summary plots

fprintf('\n===========================================================================\n');
fprintf('  COMPLETE COLLISION CHANNEL BREAKDOWN (ALL GAS & ELECTRON SPECIES)\n');
fprintf('===========================================================================\n');
fprintf('  [Electron - Potassium Collisions]\n');
fprintf('    e- + K   Elastic Scattering            : %d\n', stats.eK_elastic);
fprintf('    e- + K   Excitation 4s->4p (1.61 eV)   : %d\n', stats.eK_exc_4p);
fprintf('    e- + K   Higher Excitation (2.61 eV)   : %d\n', stats.eK_exc_high);
fprintf('    e- + K^q+ Impact Ionization (All stages): %d\n', stats.eK_ionization);
fprintf('  [Electron - Argon Collisions]\n');
fprintf('    e- + Ar  Elastic Scattering            : %d\n', stats.eAr_elastic);
fprintf('    e- + Ar  Excitation        (11.55 eV)  : %d\n', stats.eAr_excitation);
fprintf('    e- + Ar^q+ Impact Ionization (All stages): %d\n', stats.eAr_ionization);
fprintf('  [Heavy-Particle Gas Collisions]\n');
fprintf('    K  + K   Neutral Elastic Scattering    : %d\n', stats.KK_elastic);
fprintf('    Ar + Ar  Neutral Elastic Scattering    : %d\n', stats.ArAr_elastic);
fprintf('    K  + Ar  Cross-Species Elastic         : %d\n', stats.KAr_elastic);
fprintf('    K+ + K   Resonant Charge Exchange      : %d\n', stats.Ion_K_CX);
fprintf('    Ar+ + Ar Resonant Charge Exchange      : %d\n', stats.Ion_Ar_CX);
fprintf('    Ar+ + K  Asymmetric Charge Transfer    : %d\n', stats.Ion_ArK_CT);
fprintf('  [Electron - Electron Self-Collisions]\n');
fprintf('    e- + e-  Coulomb Scattering Events     : %d\n', stats.ee_Coulomb);
fprintf('===========================================================================\n');

K_names  = [{'K (Neutral)', 'K+'}, arrayfun(@(q) sprintf('K^%d+', q), 2:19, 'UniformOutput', false)];
Ar_names = [{'Ar (Neutral)', 'Ar+'}, arrayfun(@(q) sprintf('Ar^%d+', q), 2:18, 'UniformOutput', false)];
tag_str  = {'', ' <-- PRODUCED'};

fprintf('\n  FINAL SPECIES DISTRIBUTION (x_K = %.2f, x_Ar = %.2f | V = %.1f V)\n', ...
    cfg.x_K, cfg.x_Ar, cfg.V_accel);
fprintf('---------------------------------------------------------------------------\n');
for q = 0:19
    c_val = conc_K_hist(end, q+1);
    if c_val > 0 || q <= 2
        fprintf('  %-15s | Conc: %10.3e m^-3 | %6.2f %% %s\n', ...
            K_names{q+1}, c_val, 100*c_val/cfg.n_total_init, tag_str{(c_val > 0) + 1});
    end
end
fprintf('---------------------------------------------------------------------------\n');
for q = 0:18
    c_val = conc_Ar_hist(end, q+1);
    if c_val > 0 || q <= 2
        fprintf('  %-15s | Conc: %10.3e m^-3 | %6.2f %% %s\n', ...
            Ar_names{q+1}, c_val, 100*c_val/cfg.n_total_init, tag_str{(c_val > 0) + 1});
    end
end
fprintf('===========================================================================\n');

figure('Color', 'w', 'Position', [70, 70, 1320, 520]);

% Subplot 1: Collision Channels Bar Chart
subplot(1, 2, 1);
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
title('All Gas & Electron Collision Channels (Log Scale)');

% Subplot 2: Species Concentration Evolution
subplot(1, 2, 2);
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
title(sprintf('Species Evolution (x_K = %.0f%%, Ar = %.0f%%, V = %.0f V)', ...
    100*cfg.x_K, 100*cfg.x_Ar, cfg.V_accel));
ylim([cfg.macro_weight * 0.5, cfg.n_total_init * 1.5]);
legend('Location', 'eastoutside');
end