function [state, grid, stats] = step_pic_push(state, grid, stats, cfg, phys)
% STEP_PIC_PUSH Vectorized CIC Scatter -> Poisson Solve -> Gather -> 3D Boris Push

    Ny = cfg.Ny; Nx = cfg.Nx; h = cfg.h;
    cell_vol = h^2 * 1.0; % Unit 1m depth in z

    % Reset instantaneous electrode currents [A] for this time step
    stats.I_e_pos   = 0;
    stats.I_e_neg   = 0;
    stats.I_ion_pos = 0;
    stats.I_ion_neg = 0;

    % Converts 1 unit of elementary charge hit in this step to Amperes [A]
    charge_to_amps = (phys.q_e * cfg.plasma_weight * cfg.Lz) / cfg.dt;
    
    %% 1. Vectorized Bilinear Cloud-in-Cell (CIC) Charge Deposition
    rho = zeros(Ny, Nx);
    
    % Deposit Electrons (-q_e * plasma_weight)
    if ~isempty(state.e_pos)
        rho = deposit_cic_vec(rho, state.e_pos, -phys.q_e * cfg.plasma_weight, Nx, Ny, h, cell_vol);
    end
    
    % Deposit Potassium Ions (+q_K * q_e * plasma_weight)
    k_ion_idx = find(state.K_charge > 0);
    if ~isempty(k_ion_idx)
        q_k_vec = state.K_charge(k_ion_idx) * phys.q_e * cfg.plasma_weight;
        rho = deposit_cic_vec(rho, state.K_pos(k_ion_idx, :), q_k_vec, Nx, Ny, h, cell_vol);
    end
    
    % Deposit Argon Ions (+q_Ar * q_e * plasma_weight)
    ar_ion_idx = find(state.Ar_charge > 0);
    if ~isempty(ar_ion_idx)
        q_ar_vec = state.Ar_charge(ar_ion_idx) * phys.q_e * cfg.plasma_weight;
        rho = deposit_cic_vec(rho, state.Ar_pos(ar_ion_idx, :), q_ar_vec, Nx, Ny, h, cell_vol);
    end
    
    grid.rho = rho;
    
    %% 2. Solve Poisson's Equation Using Pre-Factorized build_poisson_A_BC Matrix
    b = grid.b_base;
    b(grid.interior_idx) = (h^2 / phys.eps_0) * rho(grid.interior_idx);
    
    phi_vec = grid.dA \ b;
    grid.phi = reshape(phi_vec, [Ny, Nx]);
    
    %% 3. Compute Electric Field E = -grad(phi)
    [grid.Ex, grid.Ey] = gradient(-grid.phi, h, h);
    
    x_el_min = cfg.x(grid.i_start); x_el_max = cfg.x(grid.i_end);
    y_neg_el = cfg.y(grid.j_neg);   y_pos_el = cfg.y(grid.j_pos);
    
    %% 4. Gather E & B and Advance Electrons via Vectorized 3D Boris Pusher
    if ~isempty(state.e_pos)
        xp = state.e_pos(:, 1);
        yp = state.e_pos(:, 2);
        
        [Ex_p, Ey_p] = gather_cic_vec(xp, yp, grid.Ex, grid.Ey, Nx, Ny, h);
        [Bx_p, By_p] = gather_cic_vec(xp, yp, grid.Bx, grid.By, Nx, Ny, h);
        
        q_over_m = -phys.q_e / phys.m_e;
        dt = cfg.dt;
        
        % Half electric acceleration
        vx_m = state.e_vel(:, 1) + 0.5 * q_over_m * Ex_p * dt;
        vy_m = state.e_vel(:, 2) + 0.5 * q_over_m * Ey_p * dt;
        vz_m = state.e_vel(:, 3);
        
        % Magnetic rotation
        zx = 0.5 * q_over_m * Bx_p * dt;
        zy = 0.5 * q_over_m * By_p * dt;
        s  = 2.0 ./ (1.0 + zx.^2 + zy.^2);
        
        vpx = vx_m - vz_m .* zy;
        vpy = vy_m + vz_m .* zx;
        vpz = vz_m + vx_m .* zy - vy_m .* zx;
        
        vx_p = vx_m - vpz .* (s .* zy);
        vy_p = vy_m + vpz .* (s .* zx);
        vz_p = vz_m + vpx .* (s .* zy) - vpy .* (s .* zx);
        
        % Second half electric acceleration
        vx_new = vx_p + 0.5 * q_over_m * Ex_p * dt;
        vy_new = vy_p + 0.5 * q_over_m * Ey_p * dt;
        vz_new = vz_p;
        
        xp_new = xp + vx_new * dt;
        yp_new = yp + vy_new * dt;
        
        % Electrode & Wall Boundary Absorption
        hit_pos  = (yp_new >= y_pos_el) & (xp_new >= x_el_min) & (xp_new <= x_el_max);
        hit_neg  = (yp_new <= y_neg_el) & (xp_new >= x_el_min) & (xp_new <= x_el_max);
        hit_wall = (xp_new <= 0) | (xp_new >= cfg.Lx) | (yp_new <= 0) | (yp_new >= cfg.Ly);
        
        n_e_pos_step = sum(hit_pos);
        n_e_neg_step = sum(hit_neg);

        stats.collected_pos = stats.collected_pos + n_e_pos_step;
        stats.lost_neg      = stats.lost_neg      + n_e_neg_step;
        stats.lost_wall     = stats.lost_wall     + sum(hit_wall & ~hit_pos & ~hit_neg);

        % Electron current at electrodes [A]
        stats.I_e_pos =  n_e_pos_step * charge_to_amps;
        stats.I_e_neg = -n_e_neg_step * charge_to_amps;
        
        keep = ~(hit_pos | hit_neg | hit_wall);
        state.e_pos = [xp_new(keep), yp_new(keep)];
        state.e_vel = [vx_new(keep), vy_new(keep), vz_new(keep)];
    end
    
    %% 5. Advance Heavy Particles + Neutralize Ions Striking Electrodes
    Z_pos_sum = 0;
    Z_neg_sum = 0;

    if cfg.N_macro_K > 0
        if ~isempty(k_ion_idx)
            [Ex_k, Ey_k] = gather_cic_vec(state.K_pos(k_ion_idx,1), state.K_pos(k_ion_idx,2), grid.Ex, grid.Ey, Nx, Ny, h);
            qm_k = (state.K_charge(k_ion_idx) * phys.q_e) / phys.m_K;
            state.K_vel(k_ion_idx, 1) = state.K_vel(k_ion_idx, 1) + qm_k .* Ex_k * cfg.dt;
            state.K_vel(k_ion_idx, 2) = state.K_vel(k_ion_idx, 2) + qm_k .* Ey_k * cfg.dt;
        end
        state.K_pos = state.K_pos + state.K_vel(:, 1:2) * cfg.dt;
        
        % Surface neutralization at Cathode (-)
        neut_hit_neg_K = (state.K_charge > 0) & (state.K_pos(:,2) <= y_neg_el) & ...
                         (state.K_pos(:,1) >= x_el_min) & (state.K_pos(:,1) <= x_el_max);
        if any(neut_hit_neg_K)
            Z_neg_sum = Z_neg_sum + sum(state.K_charge(neut_hit_neg_K));
            state.K_charge(neut_hit_neg_K) = 0;
            stats.ions_neutralized = stats.ions_neutralized + sum(neut_hit_neg_K);
        end

        % Optional: track ions striking Anode (+)
        neut_hit_pos_K = (state.K_charge > 0) & (state.K_pos(:,2) >= y_pos_el) & ...
                         (state.K_pos(:,1) >= x_el_min) & (state.K_pos(:,1) <= x_el_max);
        if any(neut_hit_pos_K)
            Z_pos_sum = Z_pos_sum + sum(state.K_charge(neut_hit_pos_K));
            state.K_charge(neut_hit_pos_K) = 0;
            stats.ions_neutralized = stats.ions_neutralized + sum(neut_hit_pos_K);
        end

        [state.K_pos, state.K_vel] = reflect_walls(state.K_pos, state.K_vel, cfg.Lx, cfg.Ly);
    end
    
    if cfg.N_macro_Ar > 0
        if ~isempty(ar_ion_idx)
            [Ex_a, Ey_a] = gather_cic_vec(state.Ar_pos(ar_ion_idx,1), state.Ar_pos(ar_ion_idx,2), grid.Ex, grid.Ey, Nx, Ny, h);
            qm_a = (state.Ar_charge(ar_ion_idx) * phys.q_e) / phys.m_Ar;
            state.Ar_vel(ar_ion_idx, 1) = state.Ar_vel(ar_ion_idx, 1) + qm_a .* Ex_a * cfg.dt;
            state.Ar_vel(ar_ion_idx, 2) = state.Ar_vel(ar_ion_idx, 2) + qm_a .* Ey_a * cfg.dt;
        end
        state.Ar_pos = state.Ar_pos + state.Ar_vel(:, 1:2) * cfg.dt;
        
        neut_hit_neg_Ar = (state.Ar_charge > 0) & (state.Ar_pos(:,2) <= y_neg_el) & ...
                          (state.Ar_pos(:,1) >= x_el_min) & (state.Ar_pos(:,1) <= x_el_max);
        if any(neut_hit_neg_Ar)
            Z_neg_sum = Z_neg_sum + sum(state.Ar_charge(neut_hit_neg_Ar));
            state.Ar_charge(neut_hit_neg_Ar) = 0;
            stats.ions_neutralized = stats.ions_neutralized + sum(neut_hit_neg_Ar);
        end

        neut_hit_pos_Ar = (state.Ar_charge > 0) & (state.Ar_pos(:,2) >= y_pos_el) & ...
                          (state.Ar_pos(:,1) >= x_el_min) & (state.Ar_pos(:,1) <= x_el_max);
        if any(neut_hit_pos_Ar)
            Z_pos_sum = Z_pos_sum + sum(state.Ar_charge(neut_hit_pos_Ar));
            state.Ar_charge(neut_hit_pos_Ar) = 0;
            stats.ions_neutralized = stats.ions_neutralized + sum(neut_hit_pos_Ar);
        end

        [state.Ar_pos, state.Ar_vel] = reflect_walls(state.Ar_pos, state.Ar_vel, cfg.Lx, cfg.Ly);
    end

    % Total ion current at electrodes [A]
    stats.I_ion_pos = Z_pos_sum * charge_to_amps;
    stats.I_ion_neg = Z_neg_sum * charge_to_amps;
end

function rho = deposit_cic_vec(rho, pos, q_vec, Nx, Ny, h, cell_vol)
    if isscalar(q_vec), q_vec = repmat(q_vec, size(pos, 1), 1); end
    gx = min(max(pos(:, 1) / h, 0), Nx - 1 - 1e-9);
    gy = min(max(pos(:, 2) / h, 0), Ny - 1 - 1e-9);
    
    j1 = floor(gx) + 1; i1 = floor(gy) + 1;
    j2 = j1 + 1;        i2 = i1 + 1;
    wx2 = gx - floor(gx); wx1 = 1.0 - wx2;
    wy2 = gy - floor(gy); wy1 = 1.0 - wy2;
    
    scale = q_vec / cell_vol;
    rho = rho + accumarray([i1, j1], scale .* wx1 .* wy1, [Ny, Nx]) ...
              + accumarray([i1, j2], scale .* wx2 .* wy1, [Ny, Nx]) ...
              + accumarray([i2, j1], scale .* wx1 .* wy2, [Ny, Nx]) ...
              + accumarray([i2, j2], scale .* wx2 .* wy2, [Ny, Nx]);
end

function [Fx_p, Fy_p] = gather_cic_vec(xp, yp, Fx, Fy, Nx, Ny, h)
    gx = min(max(xp / h, 0), Nx - 1 - 1e-9);
    gy = min(max(yp / h, 0), Ny - 1 - 1e-9);
    
    j1 = floor(gx) + 1; i1 = floor(gy) + 1;
    j2 = j1 + 1;        i2 = i1 + 1;
    wx2 = gx - floor(gx); wx1 = 1.0 - wx2;
    wy2 = gy - floor(gy); wy1 = 1.0 - wy2;
    
    idx11 = sub2ind([Ny, Nx], i1, j1);
    idx12 = sub2ind([Ny, Nx], i1, j2);
    idx21 = sub2ind([Ny, Nx], i2, j1);
    idx22 = sub2ind([Ny, Nx], i2, j2);
    
    Fx_p = wx1.*wy1.*Fx(idx11) + wx2.*wy1.*Fx(idx12) + wx1.*wy2.*Fx(idx21) + wx2.*wy2.*Fx(idx22);
    Fy_p = wx1.*wy1.*Fy(idx11) + wx2.*wy1.*Fy(idx12) + wx1.*wy2.*Fy(idx21) + wx2.*wy2.*Fy(idx22);
end

function [pos, vel] = reflect_walls(pos, vel, Lx, Ly)
    low_x = pos(:,1) < 0;  pos(low_x, 1)  = -pos(low_x, 1);        vel(low_x, 1)  = -vel(low_x, 1);
    high_x = pos(:,1) > Lx; pos(high_x, 1) = 2*Lx - pos(high_x, 1); vel(high_x, 1) = -vel(high_x, 1);
    low_y = pos(:,2) < 0;  pos(low_y, 2)  = -pos(low_y, 2);        vel(low_y, 2)  = -vel(low_y, 2);
    high_y = pos(:,2) > Ly; pos(high_y, 2) = 2*Ly - pos(high_y, 2); vel(high_y, 2) = -vel(high_y, 2);
end
