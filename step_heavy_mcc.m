%% STEP_HEAVY_MCC Binary elastic and charge-exchange collisions for K and Ar heavy species
function [state, stats] = step_heavy_mcc(state, stats, atomic, cfg, phys)

% 1. K - K Elastic & Resonant Charge Exchange
if cfg.N_macro_K >= 2
    n_p = floor(cfg.N_macro_K / 2);
    perm = randperm(cfg.N_macro_K);
    p1 = perm(1:n_p); p2 = perm(n_p+1 : 2*n_p);
    v_rel = vecnorm(state.K_vel(p1, :) - state.K_vel(p2, :), 2, 2);

    is_cx = ((state.K_charge(p1) == 1) & (state.K_charge(p2) == 0)) | ...
        ((state.K_charge(p1) == 0) & (state.K_charge(p2) == 1));
    sig = atomic.sig_KK_el * ones(n_p, 1); sig(is_cx) = atomic.sig_CX_KK;

    hits = find(rand(n_p, 1) < (1.0 - exp(-cfg.n_K_init * sig .* v_rel * cfg.dt)));
    for h_i = 1:length(hits)
        k = hits(h_i); i1 = p1(k); i2 = p2(k);
        if is_cx(k)
            tmp = state.K_charge(i1); state.K_charge(i1) = state.K_charge(i2); state.K_charge(i2) = tmp;
            stats.Ion_K_CX = stats.Ion_K_CX + 1;
        else
            [state.K_vel(i1,:), state.K_vel(i2,:)] = binary_elastic_3d(state.K_vel(i1,:), state.K_vel(i2,:), phys.m_K, phys.m_K);
            stats.KK_elastic = stats.KK_elastic + 1;
        end
    end
end

% 2. Ar - Ar Elastic & Resonant Charge Exchange
if cfg.N_macro_Ar >= 2
    n_p = floor(cfg.N_macro_Ar / 2);
    perm = randperm(cfg.N_macro_Ar);
    p1 = perm(1:n_p); p2 = perm(n_p+1 : 2*n_p);
    v_rel = vecnorm(state.Ar_vel(p1, :) - state.Ar_vel(p2, :), 2, 2);

    is_cx = ((state.Ar_charge(p1) == 1) & (state.Ar_charge(p2) == 0)) | ...
        ((state.Ar_charge(p1) == 0) & (state.Ar_charge(p2) == 1));
    sig = atomic.sig_ArAr_el * ones(n_p, 1); sig(is_cx) = atomic.sig_CX_ArAr;

    hits = find(rand(n_p, 1) < (1.0 - exp(-cfg.n_Ar_init * sig .* v_rel * cfg.dt)));
    for h_i = 1:length(hits)
        k = hits(h_i); i1 = p1(k); i2 = p2(k);
        if is_cx(k)
            tmp = state.Ar_charge(i1); state.Ar_charge(i1) = state.Ar_charge(i2); state.Ar_charge(i2) = tmp;
            stats.Ion_Ar_CX = stats.Ion_Ar_CX + 1;
        else
            [state.Ar_vel(i1,:), state.Ar_vel(i2,:)] = binary_elastic_3d(state.Ar_vel(i1,:), state.Ar_vel(i2,:), phys.m_Ar, phys.m_Ar);
            stats.ArAr_elastic = stats.ArAr_elastic + 1;
        end
    end
end

% 3. Cross-Species K - Ar Elastic & Asymmetric Charge Transfer (Ar+ + K -> Ar + K+)
if cfg.N_macro_K > 0 && cfg.N_macro_Ar > 0
    n_p = min(cfg.N_macro_K, cfg.N_macro_Ar);
    idx_K = randperm(cfg.N_macro_K, n_p);
    idx_A = randperm(cfg.N_macro_Ar, n_p);
    v_rel = vecnorm(state.K_vel(idx_K, :) - state.Ar_vel(idx_A, :), 2, 2);

    is_ct = (state.Ar_charge(idx_A) == 1) & (state.K_charge(idx_K) == 0);
    sig = atomic.sig_KAr_el * ones(n_p, 1); sig(is_ct) = atomic.sig_CT_ArK;

    hits = find(rand(n_p, 1) < (1.0 - exp(-max(cfg.n_K_init, cfg.n_Ar_init) * sig .* v_rel * cfg.dt)));
    for h_i = 1:length(hits)
        k = hits(h_i); ik = idx_K(k); ia = idx_A(k);
        if is_ct(k)
            state.Ar_charge(ia) = 0; state.K_charge(ik) = 1;
            stats.Ion_ArK_CT = stats.Ion_ArK_CT + 1;
        else
            [state.K_vel(ik,:), state.Ar_vel(ia,:)] = binary_elastic_3d(state.K_vel(ik,:), state.Ar_vel(ia,:), phys.m_K, phys.m_Ar);
            stats.KAr_elastic = stats.KAr_elastic + 1;
        end
    end
end
end

function [v1_new, v2_new] = binary_elastic_3d(v1, v2, m1, m2)
    v_cm  = (m1 * v1 + m2 * v2) / (m1 + m2);
    u_mag = norm(v1 - v2);
    ct = 1.0 - 2.0 * rand(); st = sqrt(max(0.0, 1.0 - ct^2)); ph = 2.0 * pi * rand();
    u_new = u_mag * [st * cos(ph), st * sin(ph), ct];
    v1_new = v_cm + (m2 / (m1 + m2)) * u_new;
    v2_new = v_cm - (m1 / (m1 + m2)) * u_new;
end