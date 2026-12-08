%% STEP_ELECTRON_MCC Electron-impact collisions with spatial secondary electron spawning
function [state, stats] = step_electron_mcc(state, stats, atomic, cfg, phys)

    N_elec = size(state.e_pos, 1);
    if N_elec == 0, return; end

    v_e_mag = vecnorm(state.e_vel, 2, 2);
    E_elec  = (0.5 * phys.m_e * v_e_mag.^2) / phys.q_e;
    e_idx   = min(max(round(E_elec / atomic.dE_lut) + 1, 1), atomic.N_lut);
    
    if cfg.N_macro_K > 0
        idx_K = randi(cfg.N_macro_K, N_elec, 1);
        qK = state.K_charge(idx_K);
        sig_ion_K = atomic.sig_ion_K_lut(sub2ind([atomic.N_lut, 20], e_idx, qK + 1));
        is_neut_K = (qK == 0);
        sig_el_K = atomic.sig_el_K_lut(e_idx) .* is_neut_K;
        sig_4p_K = atomic.sig_4p_K_lut(e_idx) .* is_neut_K;
        sig_hi_K = atomic.sig_hi_K_lut(e_idx) .* is_neut_K;
        sig_tot_K = sig_el_K + sig_4p_K + sig_hi_K + sig_ion_K;
        nu_K = cfg.n_K_init * sig_tot_K .* v_e_mag;
    else
        nu_K = zeros(N_elec, 1);
    end
    
    if cfg.N_macro_Ar > 0
        idx_Ar = randi(cfg.N_macro_Ar, N_elec, 1);
        qAr = state.Ar_charge(idx_Ar);
        sig_ion_Ar = atomic.sig_ion_Ar_lut(sub2ind([atomic.N_lut, 19], e_idx, qAr + 1));
        is_neut_Ar = (qAr == 0);
        sig_el_Ar = atomic.sig_el_Ar_lut(e_idx) .* is_neut_Ar;
        sig_ex_Ar = atomic.sig_ex_Ar_lut(e_idx) .* is_neut_Ar;
        sig_tot_Ar = sig_el_Ar + sig_ex_Ar + sig_ion_Ar;
        nu_Ar = cfg.n_Ar_init * sig_tot_Ar .* v_e_mag;
    else
        nu_Ar = zeros(N_elec, 1);
    end
    
    nu_tot = nu_K + nu_Ar;
    coll_ids = find(rand(N_elec, 1) < (1.0 - exp(-nu_tot * cfg.dt)));
    
    new_pos = zeros(length(coll_ids), 2);
    new_vel = zeros(length(coll_ids), 3);
    n_spawn = 0;
    
    for m = 1:length(coll_ids)
        e = coll_ids(m);
        Ec = E_elec(e);
        if rand() < (nu_K(e) / nu_tot(e))
            r_b = rand() * sig_tot_K(e);
            if r_b < sig_el_K(e)
                stats.eK_elastic = stats.eK_elastic + 1;
                state.e_vel(e, :) = rand_iso_3d(v_e_mag(e));
            elseif r_b < (sig_el_K(e) + sig_4p_K(e))
                stats.eK_exc_4p = stats.eK_exc_4p + 1;
                state.e_vel(e, :) = rand_iso_3d(sqrt(2 * max(Ec - 1.61, 0.05) * phys.q_e / phys.m_e));
            elseif r_b < (sig_el_K(e) + sig_4p_K(e) + sig_hi_K(e))
                stats.eK_exc_high = stats.eK_exc_high + 1;
                state.e_vel(e, :) = rand_iso_3d(sqrt(2 * max(Ec - 2.61, 0.05) * phys.q_e / phys.m_e));
            else
                p_k = idx_K(e); qk = state.K_charge(p_k);
                if qk < 19 && Ec > atomic.I_K_vec(qk + 1)
                    state.K_charge(p_k) = qk + 1;
                    stats.eK_ionization = stats.eK_ionization + 1;
                    E_rem = max(Ec - atomic.I_K_vec(qk + 1), 0.05);
                    f_split = rand();
                    state.e_vel(e, :) = rand_iso_3d(sqrt(2 * (E_rem * f_split) * phys.q_e / phys.m_e));
                    n_spawn = n_spawn + 1;
                    new_pos(n_spawn, :) = state.e_pos(e, :);
                    new_vel(n_spawn, :) = rand_iso_3d(sqrt(2 * (E_rem * (1 - f_split)) * phys.q_e / phys.m_e));
                end
            end
        else
            r_b = rand() * sig_tot_Ar(e);
            if r_b < sig_el_Ar(e)
                stats.eAr_elastic = stats.eAr_elastic + 1;
                state.e_vel(e, :) = rand_iso_3d(v_e_mag(e));
            elseif r_b < (sig_el_Ar(e) + sig_ex_Ar(e))
                stats.eAr_excitation = stats.eAr_excitation + 1;
                state.e_vel(e, :) = rand_iso_3d(sqrt(2 * max(Ec - 11.55, 0.05) * phys.q_e / phys.m_e));
            else
                p_a = idx_Ar(e); qa = state.Ar_charge(p_a);
                if qa < 18 && Ec > atomic.I_Ar_vec(qa + 1)
                    state.Ar_charge(p_a) = qa + 1;
                    stats.eAr_ionization = stats.eAr_ionization + 1;
                    E_rem = max(Ec - atomic.I_Ar_vec(qa + 1), 0.05);
                    f_split = rand();
                    state.e_vel(e, :) = rand_iso_3d(sqrt(2 * (E_rem * f_split) * phys.q_e / phys.m_e));
                    n_spawn = n_spawn + 1;
                    new_pos(n_spawn, :) = state.e_pos(e, :);
                    new_vel(n_spawn, :) = rand_iso_3d(sqrt(2 * (E_rem * (1 - f_split)) * phys.q_e / phys.m_e));
                end
            end
        end
    end
    
    if n_spawn > 0
        state.e_pos = [state.e_pos; new_pos(1:n_spawn, :)];
        state.e_vel = [state.e_vel; new_vel(1:n_spawn, :)];
    end
end

function v = rand_iso_3d(speeds)
    ct = 1.0 - 2.0 * rand(numel(speeds), 1);
    st = sqrt(max(0.0, 1.0 - ct.^2));
    ph = 2.0 * pi * rand(numel(speeds), 1);
    v  = speeds(:) .* [st .* cos(ph), st .* sin(ph), ct];
end