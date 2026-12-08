function [state, stats] = step_electron_mcc(state, stats, atomic, cfg, phys)
% STEP_ELECTRON_MCC Updates electron-neutral and electron-ion collisions for K and Ar

v_e_mag = vecnorm(state.e_vel, 2, 2);
E_elec  = (0.5 * phys.m_e * v_e_mag.^2) / phys.q_e;

% Re-energize thermalized electrons
low_mask = (E_elec <= 0.05);
if any(low_mask)
    E_new = 0.32 + cfg.V_accel * rand(sum(low_mask), 1);
    state.e_vel(low_mask, :) = rand_iso_3d(sqrt(2 * E_new * phys.q_e / phys.m_e));
    v_e_mag(low_mask) = vecnorm(state.e_vel(low_mask, :), 2, 2);
    E_elec(low_mask)  = E_new;
end

e_idx = min(max(round(E_elec / atomic.dE_lut) + 1, 1), atomic.N_lut);

if cfg.N_macro_K > 0
    idx_K     = randi(cfg.N_macro_K, cfg.N_elec, 1);
    qK        = state.K_charge(idx_K);
    sig_ion_K = atomic.sig_ion_K_lut(sub2ind([atomic.N_lut, 20], e_idx, qK + 1));
    is_neut_K = (qK == 0);
    sig_el_K  = atomic.sig_el_K_lut(e_idx) .* is_neut_K;
    sig_4p_K  = atomic.sig_4p_K_lut(e_idx) .* is_neut_K;
    sig_hi_K  = atomic.sig_hi_K_lut(e_idx) .* is_neut_K;
    sig_tot_K = sig_el_K + sig_4p_K + sig_hi_K + sig_ion_K;
    nu_K      = (cfg.n_e_beam / cfg.N_elec) * cfg.N_macro_K * sig_tot_K .* v_e_mag;
else
    nu_K = zeros(cfg.N_elec, 1);
end

if cfg.N_macro_Ar > 0
    idx_Ar     = randi(cfg.N_macro_Ar, cfg.N_elec, 1);
    qAr        = state.Ar_charge(idx_Ar);
    sig_ion_Ar = atomic.sig_ion_Ar_lut(sub2ind([atomic.N_lut, 19], e_idx, qAr + 1));
    is_neut_Ar = (qAr == 0);
    sig_el_Ar  = atomic.sig_el_Ar_lut(e_idx) .* is_neut_Ar;
    sig_ex_Ar  = atomic.sig_ex_Ar_lut(e_idx) .* is_neut_Ar;
    sig_tot_Ar = sig_el_Ar + sig_ex_Ar + sig_ion_Ar;
    nu_Ar      = (cfg.n_e_beam / cfg.N_elec) * cfg.N_macro_Ar * sig_tot_Ar .* v_e_mag;
else
    nu_Ar = zeros(cfg.N_elec, 1);
end

nu_tot   = nu_K + nu_Ar;
coll_ids = find(rand(cfg.N_elec, 1) < (1.0 - exp(-nu_tot * cfg.dt)));

for m = 1:length(coll_ids)
    e  = coll_ids(m);
    Ec = E_elec(e);
    if rand() < (nu_K(e) / nu_tot(e))
        r_b = rand() * sig_tot_K(e);
        if r_b < sig_el_K(e)
            stats.eK_elastic = stats.eK_elastic + 1;
            state.e_vel(e, :) = rand_iso_3d(v_e_mag(e));
        elseif r_b < (sig_el_K(e) + sig_4p_K(e))
            stats.eK_exc_4p = stats.eK_exc_4p + 1;
            state.e_vel(e, :) = rand_iso_3d(sqrt(2 * max(Ec - 1.61, 0.1) * phys.q_e / phys.m_e));
        elseif r_b < (sig_el_K(e) + sig_4p_K(e) + sig_hi_K(e))
            stats.eK_exc_high = stats.eK_exc_high + 1;
            state.e_vel(e, :) = rand_iso_3d(sqrt(2 * max(Ec - 2.61, 0.1) * phys.q_e / phys.m_e));
        else
            p_k = idx_K(e); qk = state.K_charge(p_k);
            if qk < 19 && Ec > atomic.I_K_vec(qk + 1)
                state.K_charge(p_k) = qk + 1;
                stats.eK_ionization = stats.eK_ionization + 1;
                E_post = max((Ec - atomic.I_K_vec(qk + 1)) * rand(), 0.1);
                state.e_vel(e, :) = rand_iso_3d(sqrt(2 * E_post * phys.q_e / phys.m_e));
            end
        end
    else
        r_b = rand() * sig_tot_Ar(e);
        if r_b < sig_el_Ar(e)
            stats.eAr_elastic = stats.eAr_elastic + 1;
            state.e_vel(e, :) = rand_iso_3d(v_e_mag(e));
        elseif r_b < (sig_el_Ar(e) + sig_ex_Ar(e))
            stats.eAr_excitation = stats.eAr_excitation + 1;
            state.e_vel(e, :) = rand_iso_3d(sqrt(2 * max(Ec - 11.55, 0.1) * phys.q_e / phys.m_e));
        else
            p_a = idx_Ar(e); qa = state.Ar_charge(p_a);
            if qa < 18 && Ec > atomic.I_Ar_vec(qa + 1)
                state.Ar_charge(p_a) = qa + 1;
                stats.eAr_ionization = stats.eAr_ionization + 1;
                E_post = max((Ec - atomic.I_Ar_vec(qa + 1)) * rand(), 0.1);
                state.e_vel(e, :) = rand_iso_3d(sqrt(2 * E_post * phys.q_e / phys.m_e));
            end
        end
    end
end
end

function v = rand_iso_3d(speeds)
ct = 1.0 - 2.0 * rand(numel(speeds), 1);
st = sqrt(max(0.0, 1.0 - ct.^2));
ph = 2.0 * pi * rand(numel(speeds), 1);
v  = speeds(:) .* [st .* cos(ph), st .* sin(ph), ct];
end