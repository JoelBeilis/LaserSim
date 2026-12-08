%% STEP_COULOMB_MCC binary Coulomb scattering for e- + e- 
function [state, stats] = step_coulomb_mcc(state, stats, cfg, phys)

N_elec = size(state.e_vel, 1);
if N_elec < 2, return; end

n_pairs = floor(N_elec / 2);
perm = randperm(N_elec);
e1 = perm(1:n_pairs);
e2 = perm(n_pairs+1 : 2*n_pairs);

u_rel = vecnorm(state.e_vel(e1, :) - state.e_vel(e2, :), 2, 2) + 1e3;
ln_Lambda = 12.0;
s_ee = (phys.q_e^4 * cfg.n_e_beam * ln_Lambda ./ (2 * pi * phys.eps_0^2 * phys.m_e^2 .* (u_rel.^3))) * cfg.dt;

active = find(s_ee > 1e-4);
if isempty(active), return; end

stats.ee_Coulomb = stats.ee_Coulomb + length(active);
for m = 1:length(active)
    idx = active(m);
    i1 = e1(idx); i2 = e2(idx);
    [state.e_vel(i1,:), state.e_vel(i2,:)] = coulomb_scatter_3d(state.e_vel(i1,:), state.e_vel(i2,:), s_ee(idx));
end
end

function [v1_new, v2_new] = coulomb_scatter_3d(v1, v2, s_var)
u = v1 - v2; u_mag = norm(u);
if u_mag < 1e-3, v1_new = v1; v2_new = v2; return; end

delta = sqrt(s_var) * randn();
sin_th = 2 * delta / (1 + delta^2);
cos_th = (1 - delta^2) / (1 + delta^2);
phi = 2 * pi * rand();

ux = u(1); uy = u(2); uz = u(3);
u_perp = sqrt(ux^2 + uy^2);
if u_perp > 1e-8 * u_mag
    du = [ (ux*uz/u_perp)*sin_th*cos(phi) - (uy*u_mag/u_perp)*sin_th*sin(phi) - ux*(1-cos_th), ...
        (uy*uz/u_perp)*sin_th*cos(phi) + (ux*u_mag/u_perp)*sin_th*sin(phi) - uy*(1-cos_th), ...
        -u_perp*sin_th*cos(phi) - uz*(1-cos_th) ];
else
    du = u_mag * [sin_th*cos(phi), sin_th*sin(phi), cos_th - 1];
end
v1_new = v1 + 0.5 * du;
v2_new = v2 - 0.5 * du;
end