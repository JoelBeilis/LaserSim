%% PLOT_SIM_RESULTS Prints PIC-MCC metrics, collision breakdown, and 2D field + species plots
function plot_sim_results(conc_K_hist, conc_Ar_hist, stats, atomic, cfg, sim_grid, state)

fprintf('\n===========================================================================\n');
fprintf('  2.5D PIC-MCC CHAMBER COLLECTION & COLLISION SUMMARY\n');
fprintf('===========================================================================\n');
fprintf('  Electrode (+) Collection : %d electrons\n', stats.collected_pos);
fprintf('  Electrode (-) Loss       : %d electrons\n', stats.lost_neg);
fprintf('  Chamber Wall Loss        : %d electrons\n', stats.lost_wall);
fprintf('  Active Electrons In-Flight: %d electrons\n', size(state.e_pos, 1));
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

K_names  = [{'K (Neutral)', 'K+'}, arrayfun(@(q) sprintf('K^%d+', q), 2:19, 'UniformOutput', false)];
Ar_names = [{'Ar (Neutral)', 'Ar+'}, arrayfun(@(q) sprintf('Ar^%d+', q), 2:18, 'UniformOutput', false)];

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
end