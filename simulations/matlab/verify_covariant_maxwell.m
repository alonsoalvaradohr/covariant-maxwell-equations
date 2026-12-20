% =========================================================================
% TATTO-06 — Verificacion Cruzada Independiente en MATLAB R2026b (Core)
% Sin dependencias de toolboxes. Lee results_metrics.json (Python),
% replica independientemente las Pruebas 1-4 mediante diferenciacion de
% jets de segundo orden y FDTD Yee 1D, verifica concordancia cruzada
% Python vs. MATLAB y exporta results_metrics_matlab.json.
% =========================================================================
function verify_covariant_maxwell()
    this_dir = fileparts(mfilename('fullpath'));
    py_json_path = fullfile(this_dir, '..', 'python', 'results_metrics.json');
    out_json_path = fullfile(this_dir, 'results_metrics_matlab.json');

    py = jsondecode(fileread(py_json_path));

    % Constantes SI (identicas al estandar CODATA / SI 2019)
    c = 299792458.0;
    mu0 = 4.0e-7 * pi;
    eps0 = 1.0 / (mu0 * c^2);
    Z0 = mu0 * c;
    eta = diag([1, -1, -1, -1]);

    [eps_up, eps_low] = build_levi_civita(eta);

    % Contraccion de Levi-Civita
    lc_err = 0.0;
    eye4 = eye(4);
    for g = 1:4
        for d = 1:4
            for m = 1:4
                for n = 1:4
                    s = sum(sum(eps_up(:,:,g,d) .* eps_low(:,:,m,n)));
                    expv = -2.0 * (eye4(g,m)*eye4(d,n) - eye4(g,n)*eye4(d,m));
                    lc_err = max(lc_err, abs(s - expv));
                end
            end
        end
    end

    B0 = py.metadata.B0_ref_T;
    L  = py.metadata.L_ref_m;
    pts = [
         0.42, -0.31,  0.58,  0.27;
        -0.63,  0.74, -0.22,  0.49;
         0.81,  0.19,  0.44, -0.66
    ] * L;

    % --- Prueba 1: 3 familias suaves parametricas (2 -> 4, doble dual, formas, d_b J^b) ---
    fam_names = {'plane_wave', 'sourced_gaussian', 'oblique_superposition'};
    max_t1 = 0.0;
    max_dd = 0.0;
    max_mat = 0.0;
    max_dF = 0.0;
    max_dsF = 0.0;
    max_divJ = 0.0;
    t1_struct = struct();

    for fi = 1:numel(fam_names)
        fname = fam_names{fi};
        sc = B0 / L;
        egE = 0.0; eAmp = 0.0; egB = 0.0; eFar = 0.0;
        eDD = 0.0; eMat = 0.0; edF = 0.0; edsF = 0.0; eDivJ = 0.0;

        for pi_idx = 1:size(pts,1)
            x = pts(pi_idx,:)';
            st = eval_fields(fname, x, B0, L, c, mu0, eta, eps_up, eps_low);

            r_b0 = abs((st.divE/c - st.rho/(eps0*c)) - (st.divF_up(1) - mu0*st.J_up(1))) / sc;
            r_ge = abs(st.divE - st.rho/eps0) / (c*sc);
            amp_v = st.curlB - (1/c^2)*st.dtE - mu0*st.J_vec;
            r_bi = max(abs(amp_v - (st.divF_up(2:4) - mu0*st.J_up(2:4)))) / sc;
            r_am = max(abs(amp_v)) / sc;

            r_gb = max(abs(st.divB)/sc, abs(st.divFt_up(1) - st.divB)/sc);
            r_fa = max(max(abs(st.curlE + st.dtB))/(c*sc), ...
                       max(abs(st.divFt_up(2:4) + (st.curlE + st.dtB)/c))/sc);

            egE  = max([egE, r_b0, r_ge]);
            eAmp = max([eAmp, r_bi, r_am]);
            egB  = max(egB, r_gb);
            eFar = max(eFar, r_fa);
            eDD  = max(eDD, max(abs(st.Ftt_up(:) + st.F_up(:))) / B0);
            eMat = max([eMat, max(abs(st.F_up(:) - st.F_exp(:)))/B0, ...
                              max(abs(st.Ft_up(:) - st.Ft_exp(:)))/B0]);
            edF  = max(edF, ext_dF_res(st.dF_low) / sc);
            edsF = max(edsF, ext_dstarF_res(st.dF_low, st.J_up, eta, eps_low, mu0) / sc);

            % Conservacion de carga exacta via complex-step sobre Jet2: d_b(d_a F^{ab}) = 0
            h_cs = 1e-30 * L;
            divdiv = 0.0;
            for b = 1:4
                xc = complex(x);
                xc(b) = xc(b) + 1i * h_cs;
                stc = eval_fields(fname, xc, B0, L, c, mu0, eta, eps_up, eps_low);
                divdiv = divdiv + imag(stc.divF_up(b)) / h_cs;
            end
            eDivJ = max(eDivJ, abs(divdiv) / (sc / L));
        end

        t1_struct.(fname) = struct( ...
            'gauss_electric_rel_err', egE, ...
            'ampere_maxwell_rel_err', eAmp, ...
            'gauss_magnetic_rel_err', egB, ...
            'faraday_rel_err', eFar, ...
            'double_dual_rel_err', eDD, ...
            'matrix_bijection_rel_err', eMat, ...
            'exterior_dF_rel_err', edF, ...
            'exterior_dstarF_rel_err', edsF, ...
            'charge_conservation_rel_err', eDivJ);

        max_t1   = max([max_t1, egE, eAmp, egB, eFar]);
        max_dd   = max(max_dd, eDD);
        max_mat  = max(max_mat, eMat);
        max_dF   = max(max_dF, edF);
        max_dsF  = max(max_dsF, edsF);
        max_divJ = max(max_divJ, eDivJ);
    end

    % --- Prueba 2: Calibre de Lorenz e invariancia de calibre ---
    err_lor = 0.0; err_wave = 0.0; err_ginv = 0.0;
    scL = B0 / L;
    for pi_idx = 1:size(pts,1)
        x = pts(pi_idx,:)';
        st  = eval_fields('lorenz_sourced', x, B0, L, c, mu0, eta, eps_up, eps_low);
        stg = eval_fields('lorenz_shifted', x, B0, L, c, mu0, eta, eps_up, eps_low);
        err_lor = max(err_lor, abs(trace(st.dA_up)) / B0);
        boxA = zeros(4,1);
        for b = 1:4
            H = squeeze(st.ddA_up(b,:,:));
            boxA(b) = sum(sum(eta .* H));
        end
        err_wave = max(err_wave, max(abs(boxA - mu0*st.J_up)) / scL);
        err_ginv = max(err_ginv, max(abs(stg.F_low(:) - st.F_low(:))) / B0);
    end

    % --- Prueba 3: Boosts 3D de Lorentz e invariantes ---
    n_hat = py.metadata.boost_axis_unit(:);
    x0 = pts(1,:)';
    st0 = eval_fields('sourced_gaussian', x0, B0, L, c, mu0, eta, eps_up, eps_low);
    I1_0 = -0.5 * sum(sum(st0.F_low .* st0.F_up));
    I2_0 = -0.25 * sum(sum(st0.F_low .* st0.Ft_up));

    betas = [0.3, 0.7, 0.95];
    max_b_I1 = 0.0; max_b_I2 = 0.0; max_b_eq = 0.0; max_b_met = 0.0;
    boost_cross_E_diff = 0.0;
    boost_cross_B_diff = 0.0;

    for bi = 1:numel(betas)
        bm = betas(bi);
        Lm = boost_mat(bm * n_hat);
        Li = boost_mat(-bm * n_hat);
        met_e = max(max(abs(Lm' * eta * Lm - eta)));
        Fp = Lm * st0.F_up * Lm';
        Flp = eta * Fp * eta;
        Ftp = zeros(4,4);
        for a = 1:4
            for b = 1:4
                Ftp(a,b) = 0.5 * sum(sum(squeeze(eps_up(a,b,:,:)) .* Flp));
            end
        end
        Jp = Lm * st0.J_up;
        dFp = contract_dF_boost(Li, Lm, st0.dF_up);
        dFtp = contract_dF_boost(Li, Lm, st0.dFt_up);
        divFp = zeros(4,1); divFtp = zeros(4,1);
        for b = 1:4
            for a = 1:4
                divFp(b)  = divFp(b)  + dFp(a,a,b);
                divFtp(b) = divFtp(b) + dFtp(a,a,b);
            end
        end
        I1_p = -0.5 * sum(sum(Flp .* Fp));
        I2_p = -0.25 * sum(sum(Flp .* Ftp));
        eI1 = abs(I1_p - I1_0) / B0^2;
        eI2 = abs(I2_p - I2_0) / B0^2;
        scp = max(abs(divFp)) + 1e-30;
        eeq = max(max(abs(divFp - mu0*Jp))/scp, max(abs(divFtp))/scp);

        max_b_I1 = max(max_b_I1, eI1);
        max_b_I2 = max(max_b_I2, eI2);
        max_b_eq = max(max_b_eq, eeq);
        max_b_met = max(max_b_met, met_e);

        % Concordancia cruzada con Python
        py_b = py.test3_lorentz_boosts.boosts(bi);
        Ep = -c * Fp(1, 2:4)';
        Bp = [-Fp(3,4); Fp(2,4); -Fp(2,3)];
        boost_cross_E_diff = max(boost_cross_E_diff, abs(norm(Ep)/(c*B0) - py_b.E_prime_over_cB0));
        boost_cross_B_diff = max(boost_cross_B_diff, abs(norm(Bp)/B0 - py_b.B_prime_over_B0));
    end

    % --- Prueba 4: FDTD Yee 1D (S=0.5 y S=1.0) ---
    f05 = run_fdtd(0.5, 400, 1.0, c, mu0, eps0, Z0);
    f10 = run_fdtd(1.0, 400, 1.0, c, mu0, eps0, Z0);

    cross_fdtd_l2_05  = abs(f05.final_l2_rel_err - py.test4_fdtd_yee.courant_0p5.final_l2_rel_err);
    cross_fdtd_l2_10  = abs(f10.final_l2_rel_err - py.test4_fdtd_yee.courant_1p0.final_l2_rel_err);
    cross_fdtd_Z_05   = abs(f05.impedance_rel_err - py.test4_fdtd_yee.courant_0p5.impedance_rel_err);
    cross_fdtd_Z_10   = abs(f10.impedance_rel_err - py.test4_fdtd_yee.courant_1p0.impedance_rel_err);
    cross_fdtd_fft_05 = abs(f05.fft_mode4_vphase_rel_err - py.test4_fdtd_yee.courant_0p5.fft_mode4_vphase_rel_err);
    cross_fdtd_fft_10 = abs(f10.fft_mode4_vphase_rel_err - py.test4_fdtd_yee.courant_1p0.fft_mode4_vphase_rel_err);
    cross_I1_ref      = abs(I1_0 - py.test3_lorentz_boosts.I1_ref_T2) / B0^2;
    cross_I2_ref      = abs(I2_0 - py.test3_lorentz_boosts.I2_ref_T2) / B0^2;

    max_cross_tensor = max([cross_I1_ref, cross_I2_ref, boost_cross_E_diff, boost_cross_B_diff]);
    max_cross_fdtd   = max([cross_fdtd_l2_05, cross_fdtd_l2_10, cross_fdtd_Z_05, cross_fdtd_Z_10, ...
                            cross_fdtd_fft_05, cross_fdtd_fft_10]);

    res = struct();
    res.metadata = struct( ...
        'project', 'TATTO-06', ...
        'engine', ['MATLAB ' version()], ...
        'signature', '(+1, -1, -1, -1)');
    res.levi_civita_contraction_err = lc_err;
    res.test1_expansion_2_to_4 = t1_struct;
    res.test2_gauge_and_lorenz = struct( ...
        'lorenz_condition_rel_err', err_lor, ...
        'wave_equation_rel_err', err_wave, ...
        'gauge_invariance_F_rel_err', err_ginv);
    res.test3_lorentz_boosts = struct( ...
        'I1_ref_T2', I1_0, ...
        'I2_ref_T2', I2_0, ...
        'max_metric_err', max_b_met, ...
        'max_I1_rel_err', max_b_I1, ...
        'max_I2_rel_err', max_b_I2, ...
        'max_covariant_eq_err', max_b_eq);
    res.test4_fdtd_yee = struct( ...
        'courant_0p5', f05, ...
        'courant_1p0', f10);
    res.cross_check_python_vs_matlab = struct( ...
        'I1_ref_rel_diff', cross_I1_ref, ...
        'I2_ref_rel_diff', cross_I2_ref, ...
        'boost_E_prime_max_diff', boost_cross_E_diff, ...
        'boost_B_prime_max_diff', boost_cross_B_diff, ...
        'fdtd_S05_l2_diff', cross_fdtd_l2_05, ...
        'fdtd_S10_l2_diff', cross_fdtd_l2_10, ...
        'fdtd_S05_Z_diff', cross_fdtd_Z_05, ...
        'fdtd_S10_Z_diff', cross_fdtd_Z_10, ...
        'fdtd_S05_fft_diff', cross_fdtd_fft_05, ...
        'fdtd_S10_fft_diff', cross_fdtd_fft_10, ...
        'max_tensor_lorentz_diff', max_cross_tensor, ...
        'max_fdtd_diff', max_cross_fdtd);
    res.summary_max_residuals = struct( ...
        'max_test1_2_to_4', max_t1, ...
        'max_double_dual', max_dd, ...
        'max_matrix_bijection', max_mat, ...
        'max_exterior_dF', max_dF, ...
        'max_exterior_dstarF', max_dsF, ...
        'max_charge_conservation', max_divJ, ...
        'max_test2_gauge', max([err_lor, err_wave, err_ginv]), ...
        'max_test3_lorentz', max([max_b_I1, max_b_I2, max_b_eq]));

    fid = fopen(out_json_path, 'w', 'n', 'UTF-8');
    fprintf(fid, '%s\n', jsonencode(res, 'PrettyPrint', true));
    fclose(fid);

    fprintf('=== TATTO-06 MATLAB VERIFICATION COMPLETE ===\n');
    fprintf('max_test1=%.3e max_dd=%.3e max_dF=%.3e max_dsF=%.3e max_divJ=%.3e\n', ...
        max_t1, max_dd, max_dF, max_dsF, max_divJ);
    fprintf('max_test2=%.3e max_test3=%.3e\n', res.summary_max_residuals.max_test2_gauge, res.summary_max_residuals.max_test3_lorentz);
    fprintf('CROSS Python-MATLAB: tensor/Lorentz=%.3e  FDTD=%.3e\n', max_cross_tensor, max_cross_fdtd);
    fprintf('FDTD S=0.5: L2=%.3e dU/U=%.3e Z_err=%.3e FFT_m4=%.3e\n', ...
        f05.final_l2_rel_err, f05.max_abs_energy_rel_drift, f05.impedance_rel_err, f05.fft_mode4_vphase_rel_err);
    fprintf('FDTD S=1.0: L2=%.3e dU/U=%.3e Z_err=%.3e FFT_m4=%.3e\n', ...
        f10.final_l2_rel_err, f10.max_abs_energy_rel_drift, f10.impedance_rel_err, f10.fft_mode4_vphase_rel_err);
end

% =========================================================================
% Utilidades tensoriales y de jets de segundo orden
% =========================================================================
function [eps_up, eps_low] = build_levi_civita(eta)
    eps_up = zeros(4,4,4,4);
    P = perms(1:4);
    for r = 1:size(P,1)
        p = P(r,:);
        inv_cnt = 0;
        for i = 1:4
            for j = i+1:4
                if p(i) > p(j), inv_cnt = inv_cnt + 1; end
            end
        end
        sgn = 1.0;
        if mod(inv_cnt,2) == 1, sgn = -1.0; end
        eps_up(p(1),p(2),p(3),p(4)) = sgn;
    end
    eps_low = zeros(4,4,4,4);
    for a = 1:4
        for b = 1:4
            for c = 1:4
                for d = 1:4
                    eps_low(a,b,c,d) = eta(a,a)*eta(b,b)*eta(c,c)*eta(d,d)*eps_up(a,b,c,d);
                end
            end
        end
    end
end

function j = j_const(v), j = struct('v', v, 'g', zeros(4,1), 'h', zeros(4,4)); end
function j = j_var(idx, val)
    g = zeros(4,1); g(idx) = 1.0;
    j = struct('v', val, 'g', g, 'h', zeros(4,4));
end
function r = j_add(a, b), r = struct('v', a.v+b.v, 'g', a.g+b.g, 'h', a.h+b.h); end
function r = j_scl(c, a), r = struct('v', c*a.v, 'g', c*a.g, 'h', c*a.h); end
function r = j_mul(a, b)
    r = struct('v', a.v*b.v, 'g', a.v*b.g + b.v*a.g, ...
               'h', a.v*b.h + b.v*a.h + a.g*b.g.' + b.g*a.g.');
end
function r = j_sin(u)
    s = sin(u.v); c = cos(u.v);
    r = struct('v', s, 'g', c*u.g, 'h', c*u.h - s*(u.g*u.g.'));
end
function r = j_cos(u)
    c = cos(u.v); s = sin(u.v);
    r = struct('v', c, 'g', -s*u.g, 'h', -s*u.h - c*(u.g*u.g.'));
end
function r = j_exp(u)
    e = exp(u.v);
    r = struct('v', e, 'g', e*u.g, 'h', e*(u.h + u.g*u.g.'));
end

function Aj = plane_wave_jet(xv, B0, kvec, pol_dir)
    k0 = norm(kvec);
    pol = pol_dir - (dot(pol_dir, kvec)/dot(kvec, kvec)) * kvec;
    pol = pol / norm(pol);
    amp = B0 / k0;
    ph = j_add(j_add(j_scl(k0, xv{1}), j_scl(-kvec(1), xv{2})), ...
               j_add(j_scl(-kvec(2), xv{3}), j_scl(-kvec(3), xv{4})));
    s = j_scl(amp, j_sin(ph));
    Aj = {j_const(0), j_scl(pol(1), s), j_scl(pol(2), s), j_scl(pol(3), s)};
end

function Aj = eval_A_jet(fname, x, B0, L)
    xv = {j_var(1,x(1)), j_var(2,x(2)), j_var(3,x(3)), j_var(4,x(4))};
    invL = 1.0 / L;
    u0 = j_scl(invL, xv{1}); u1 = j_scl(invL, xv{2});
    u2 = j_scl(invL, xv{3}); u3 = j_scl(invL, xv{4});

    switch fname
        case 'plane_wave'
            Aj = plane_wave_jet(xv, B0, [0.8; -0.5; 1.1]/L, [0.4; 1.0; -0.3]);
        case 'sourced_gaussian'
            q = j_add(j_add(j_mul(u0,u0), j_mul(u1,u1)), j_add(j_mul(u2,u2), j_mul(u3,u3)));
            env = j_exp(j_scl(-0.35, q));
            sc = B0 * L;
            p0 = j_add(j_add(j_scl(1.1,u0), j_scl(0.7,u1)), j_scl(-0.5,u2));
            p1 = j_add(j_add(j_scl(0.9,u0), j_scl(0.4,u2)), j_scl(0.8,u3));
            p2 = j_add(j_add(j_scl(0.5,u0), j_scl(-1.2,u1)), j_scl(0.3,u3));
            p3 = j_add(j_add(j_scl(1.3,u0), j_scl(0.6,u1)), j_scl(0.9,u2));
            Aj = {j_scl( 0.85*sc, j_mul(env, j_cos(p0))), ...
                  j_scl( 0.60*sc, j_mul(env, j_sin(p1))), ...
                  j_scl(-0.75*sc, j_mul(env, j_cos(p2))), ...
                  j_scl( 0.45*sc, j_mul(env, j_sin(p3)))};
        case 'oblique_superposition'
            a1 = plane_wave_jet(xv, 0.7*B0, [1.2; -0.7; 0.9]/L, [0.3; 1.0; -0.2]);
            a2 = plane_wave_jet(xv, 0.9*B0, [-0.5; 1.4; 0.6]/L, [1.0; 0.1; 0.5]);
            s = 0.5 * B0 * L;
            e0 = j_scl(0.4*s, j_add(j_add(j_mul(u1,u1), j_scl(-0.5,j_mul(u2,u2))), j_scl(0.3,j_mul(u3,u3))));
            e1 = j_scl(0.3*s, j_mul(j_sin(j_scl(0.8,u2)), j_cos(j_scl(0.6,u3))));
            e2 = j_scl(-0.25*s, j_mul(j_cos(j_scl(0.7,u1)), j_sin(j_scl(0.5,u3))));
            e3 = j_scl(0.35*s, j_mul(u1,u2));
            Aj = {j_add(j_add(a1{1},a2{1}),e0), j_add(j_add(a1{2},a2{2}),e1), ...
                  j_add(j_add(a1{3},a2{3}),e2), j_add(j_add(a1{4},a2{4}),e3)};
        case {'lorenz_sourced', 'lorenz_shifted'}
            w=1.15; a=0.80; b=1.35; g=0.95; s=B0*L;
            cw=j_cos(j_scl(w,u0)); sw=j_sin(j_scl(w,u0));
            ca=j_cos(j_scl(a,u1)); sa=j_sin(j_scl(a,u1));
            cb=j_cos(j_scl(b,u2)); sb=j_sin(j_scl(b,u2));
            cg=j_cos(j_scl(g,u3)); sg=j_sin(j_scl(g,u3));
            Aj = {j_scl(s, j_mul(j_mul(sw,ca),sb)), ...
                  j_scl(s, j_add(j_scl(-w/a, j_mul(j_mul(cw,sa),sb)), j_scl(0.5, j_mul(cb,sg)))), ...
                  j_scl(0.6*s, j_mul(j_mul(cw,cg),sa)), ...
                  j_scl(0.4*s, j_mul(j_mul(sw,ca),sb))};
            if strcmp(fname, 'lorenz_shifted')
                sc = B0 * L^2 * 0.7;
                arg = j_add(j_add(j_scl(0.6,u0), j_scl(-0.8,u1)), j_add(j_scl(0.5,u2), j_scl(0.9,u3)));
                env = j_exp(j_scl(-0.1, j_add(j_mul(u1,u1), j_mul(u2,u2))));
                sa_c = j_sin(arg); ca_c = j_cos(arg);
                g0 = j_scl(sc, j_mul(env, j_scl(0.6*invL, ca_c)));
                g1 = j_scl(sc, j_mul(env, j_add(j_scl(-0.8*invL, ca_c), j_scl(-0.2*invL, j_mul(u1,sa_c)))));
                g2 = j_scl(sc, j_mul(env, j_add(j_scl( 0.5*invL, ca_c), j_scl(-0.2*invL, j_mul(u2,sa_c)))));
                g3 = j_scl(sc, j_mul(env, j_scl(0.9*invL, ca_c)));
                Aj = {j_add(Aj{1}, g0), j_add(Aj{2}, j_scl(-1,g1)), ...
                      j_add(Aj{3}, j_scl(-1,g2)), j_add(Aj{4}, j_scl(-1,g3))};
            end
        otherwise
            error('Familia desconocida: %s', fname);
    end
end

function st = eval_fields(fname, x, B0, L, c, mu0, eta, eps_up, ~)
    Aj = eval_A_jet(fname, x, B0, L);
    dA_up = zeros(4,4);
    ddA_up = zeros(4,4,4);
    for m = 1:4
        dA_up(m,:) = Aj{m}.g.';
        ddA_up(m,:,:) = Aj{m}.h;
    end
    dA_low = zeros(4,4); ddA_low = zeros(4,4,4);
    for a = 1:4
        for n = 1:4
            dA_low(a,n) = eta(n,n) * dA_up(n,a);
            for b = 1:4
                ddA_low(a,b,n) = eta(n,n) * ddA_up(n,a,b);
            end
        end
    end
    F_low = dA_low - dA_low.';
    dF_low = ddA_low - permute(ddA_low, [1,3,2]);
    F_up = eta * F_low * eta;
    dF_up = zeros(4,4,4);
    for r = 1:4
        dF_up(r,:,:) = eta * squeeze(dF_low(r,:,:)) * eta;
    end
    Ft_up = zeros(4,4); dFt_up = zeros(4,4,4);
    for a = 1:4
        for b = 1:4
            e_ab = squeeze(eps_up(a,b,:,:));
            Ft_up(a,b) = 0.5 * sum(sum(e_ab .* F_low));
            for r = 1:4
                dFt_up(r,a,b) = 0.5 * sum(sum(e_ab .* squeeze(dF_low(r,:,:))));
            end
        end
    end
    Ft_low = eta * Ft_up * eta;
    Ftt_up = zeros(4,4);
    for a = 1:4
        for b = 1:4
            Ftt_up(a,b) = 0.5 * sum(sum(squeeze(eps_up(a,b,:,:)) .* Ft_low));
        end
    end

    E = -c * F_up(1, 2:4)';
    B = [-F_up(3,4); F_up(2,4); -F_up(2,3)];
    dE = -c * squeeze(dF_up(:,1,2:4));
    dB = [-dF_up(:,3,4), dF_up(:,2,4), -dF_up(:,2,3)];
    dtE = c * dE(1,:)'; dtB = c * dB(1,:)';
    divE = trace(dE(2:4,:)); divB = trace(dB(2:4,:));
    curlE = [dE(3,3)-dE(4,2); dE(4,1)-dE(2,3); dE(2,2)-dE(3,1)];
    curlB = [dB(3,3)-dB(4,2); dB(4,1)-dB(2,3); dB(2,2)-dB(3,1)];

    divF_up = zeros(4,1); divFt_up = zeros(4,1);
    for b = 1:4
        for a = 1:4
            divF_up(b)  = divF_up(b)  + dF_up(a,a,b);
            divFt_up(b) = divFt_up(b) + dFt_up(a,a,b);
        end
    end
    J_up = divF_up / mu0;
    ec = E / c;
    F_exp = [0, -ec(1), -ec(2), -ec(3); ec(1), 0, -B(3), B(2); ec(2), B(3), 0, -B(1); ec(3), -B(2), B(1), 0];
    Ft_exp = [0, -B(1), -B(2), -B(3); B(1), 0, ec(3), -ec(2); B(2), -ec(3), 0, ec(1); B(3), ec(2), -ec(1), 0];

    st = struct('dA_up', dA_up, 'ddA_up', ddA_up, 'F_low', F_low, 'F_up', F_up, ...
                'Ft_up', Ft_up, 'Ftt_up', Ftt_up, 'dF_low', dF_low, 'dF_up', dF_up, ...
                'dFt_up', dFt_up, 'divF_up', divF_up, 'divFt_up', divFt_up, ...
                'J_up', J_up, 'rho', J_up(1)/c, 'J_vec', J_up(2:4), ...
                'E', E, 'B', B, 'divE', divE, 'divB', divB, ...
                'curlE', curlE, 'curlB', curlB, 'dtE', dtE, 'dtB', dtB, ...
                'F_exp', F_exp, 'Ft_exp', Ft_exp);
end

function mx = ext_dF_res(dF_low)
    mx = 0.0;
    C = nchoosek(1:4, 3);
    for r = 1:size(C,1)
        l = C(r,1); m = C(r,2); n = C(r,3);
        mx = max(mx, abs(dF_low(l,m,n) + dF_low(m,n,l) + dF_low(n,l,m)));
    end
end

function mx = ext_dstarF_res(dF_low, J_up, eta, eps_low, mu0)
    dF_up = zeros(4,4,4);
    for a = 1:4
        dF_up(a,:,:) = eta * squeeze(dF_low(a,:,:)) * eta;
    end
    dstarF = zeros(4,4,4);
    for a = 1:4
        for b = 1:4
            for c = 1:4
                dstarF(a,b,c) = 0.5 * sum(sum(squeeze(eps_low(b,c,:,:)) .* squeeze(dF_up(a,:,:))));
            end
        end
    end
    mx = 0.0;
    C = nchoosek(1:4, 3);
    for r = 1:size(C,1)
        a = C(r,1); b = C(r,2); c = C(r,3);
        lhs = dstarF(a,b,c) + dstarF(b,c,a) + dstarF(c,a,b);
        starJ = sum(eps_low(:,a,b,c) .* J_up);
        mx = max(mx, abs(lhs + mu0 * starJ));
    end
end

function L = boost_mat(b)
    b2 = dot(b,b);
    if b2 == 0, L = eye(4); return; end
    g = 1.0 / sqrt(1.0 - b2);
    L = eye(4);
    L(1,1) = g;
    L(1,2:4) = -g * b';
    L(2:4,1) = -g * b;
    L(2:4,2:4) = eye(3) + ((g - 1.0)/b2) * (b * b');
end

function out = contract_dF_boost(Li, Lm, dF)
    out = zeros(4,4,4);
    for a = 1:4
        for b = 1:4
            for c = 1:4
                s = 0.0;
                for r = 1:4
                    if Li(r,a) == 0, continue; end
                    M = Lm * squeeze(dF(r,:,:)) * Lm';
                    s = s + Li(r,a) * M(b,c);
                end
                out(a,b,c) = s;
            end
        end
    end
end

function out = run_fdtd(courant, n_cells, n_periods, c, mu0, eps0, Z0)
    L_dom = 10.0;
    dz = L_dom / n_cells;
    dt = courant * dz / c;
    n_steps = round((n_periods * L_dom) / (c * dt));
    B0 = 1.0e-6; E0 = c * B0;
    z0 = 0.25 * L_dom; sigma = 0.045 * L_dom;

    zE = (0:n_cells-1)' * dz;
    zB = ((0:n_cells-1)' + 0.5) * dz;
    Ey = E0 * exp(-0.5 * ((zE - z0) / sigma).^2);
    Bx = -(E0 / c) * exp(-0.5 * ((zB - z0 - 0.5*c*dt) / sigma).^2);

    Bx_minus_half = -(E0 / c) * exp(-0.5 * ((zB - z0 + 0.5*c*dt) / sigma).^2);
    U0 = 0.5 * dz * sum(eps0 * Ey.^2 + (Bx_minus_half .* Bx) / mu0);
    max_dU = 0.0; max_I1 = 0.0;
    Bx_prev = Bx_minus_half;
    mode_idx = 4;
    mode4_t = zeros(n_steps + 1, 1);

    for n = 0:n_steps
        fe = fft(Ey);
        mode4_t(n + 1) = fe(mode_idx + 1);
        U = 0.5 * dz * sum(eps0 * Ey.^2 + (Bx_prev .* Bx) / mu0);
        max_dU = max(max_dU, abs((U - U0) / U0));
        Bx_sync = 0.5 * (Bx_prev + Bx);
        Bx_at_E = 0.5 * (Bx_sync + circshift(Bx_sync, 1));
        I1 = (Ey/c).^2 - Bx_at_E.^2;
        max_I1 = max(max_I1, sqrt(mean((I1 / B0^2).^2)));
        if n == n_steps, break; end
        Bx_prev = Bx;
        Ey = Ey + (c^2 * dt / dz) * (Bx - circshift(Bx, 1));
        Bx = Bx + (dt / dz) * (circshift(Ey, -1) - Ey);
    end

    shift = mod(c * n_steps * dt, L_dom);
    z_eff = mod(zE - z0 - shift + 0.5*L_dom, L_dom) - 0.5*L_dom;
    Ey_ex = E0 * exp(-0.5 * (z_eff / sigma).^2);
    l2_err = norm(Ey - Ey_ex) / norm(Ey_ex);
    [~, idx_pk] = max(abs(Ey));
    Z_meas = abs(Ey(idx_pk)) / (abs(Bx_at_E(idx_pk)) / mu0);
    k_ref = 2*pi*mode_idx/L_dom;
    w_yee = (2/dt) * asin(courant * sin(0.5 * k_ref * dz));

    % Medicion directa via FFT temporal (ventana Hann, zero-padding) de mode4_t
    n_fft = 65536;
    m_len = numel(mode4_t);
    win = 0.5 * (1.0 - cos(2*pi*(0:m_len-1)'/(m_len-1)));
    spec = abs(fft(mode4_t .* win, n_fft));
    [~, idx_m] = max(spec);
    if idx_m <= n_fft/2 + 1
        f_bin = (idx_m - 1) / (n_fft * dt);
    else
        f_bin = (idx_m - 1 - n_fft) / (n_fft * dt);
    end
    if idx_m > 1 && idx_m < n_fft
        y1 = log(spec(idx_m - 1)); y2 = log(spec(idx_m)); y3 = log(spec(idx_m + 1));
        delta_f = 0.5 * (y1 - y3) / (y1 - 2.0*y2 + y3);
        f_peak = f_bin + delta_f / (n_fft * dt);
    else
        f_peak = f_bin;
    end
    w_fft = abs(2*pi*f_peak);

    out = struct( ...
        'courant', courant, ...
        'n_cells', n_cells, ...
        'n_steps', n_steps, ...
        'max_abs_energy_rel_drift', max_dU, ...
        'final_l2_rel_err', l2_err, ...
        'measured_impedance_ohm', Z_meas, ...
        'theoretical_Z0_ohm', Z0, ...
        'impedance_rel_err', abs(Z_meas - Z0) / Z0, ...
        'max_I1_rms_norm', max_I1, ...
        'I2_exact_zero', 0.0, ...
        'yee_dispersion_vphase_rel_err', abs((w_yee/k_ref) - c) / c, ...
        'fft_mode4_vphase_rel_err', abs((w_fft/k_ref) - c) / c);
end
