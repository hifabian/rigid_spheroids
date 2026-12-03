clc
clear
close all

addpath(genpath('src/'));
run('src/config.m');   % defines outputPath

%% Comparison with: Férec et al, JNNFM 155, 20-29 (2008).
t0 = 0:0.1:30;                 % time in units of t*Pe (kept fixed)
Pe = [1, 10, 100, 1000];
nPe = numel(Pe);

tc = cell(1, nPe); Sxxc = cell(1, nPe); Sxzc = cell(1, nPe); Szzc = cell(1, nPe);
ferec_Lmax = zeros(1, nPe);

for idx = 1:nPe

    % Find Lmax
    psi0coeff = solve_steady(2048, 1.0, Pe(idx), 0, 0, 'Ladaptive', true);
    [Lmax, ~] = size(psi0coeff);
    Lmax = 2*(Lmax)^0.5-2;

    % Solve unsteady
    psi0coeff = solve_steady(Lmax, 1.0, 0, 0, 0);
    tScaled = t0 ./ Pe(idx);   % Rescaled time
    [tScaled, psicoeff] = solve_unsteady(tScaled, psi0coeff, Lmax, 1.0, Pe(idx), 0, 0, 1);

    Q = order_matrix(psicoeff, 'type', 'xy');

    tc{idx}  = tScaled(:) .* Pe(idx);   % back to t*Pe
    Sxxc{idx} = Q(:,1);
    Sxzc{idx} = Q(:,4);
    Szzc{idx} = Q(:,2);
    ferec_Lmax(idx) = Lmax;
end

% Stack into (nt x nPe) matrices, NaN-padded in case the lengths differ
nt = max(cellfun(@numel, tc));
padc = @(c) cell2mat(cellfun(@(x) [x(:); nan(nt-numel(x), 1)], c, 'UniformOutput', false));
ferec_Pe  = Pe;
ferec_t   = padc(tc);
ferec_Sxx = padc(Sxxc);
ferec_Sxz = padc(Sxzc);
ferec_Szz = padc(Szzc);

%% Comparison with: Talbot et al, Phys. Rev. E 110, 044143 (2024).
invPe = logspace(-3,0,30);
n = numel(invPe);

% Test: solve_steady (slow for this!)
talbot_beta = [0.9, 1.0];
talbot_Sx = zeros(n, 2); talbot_Sy = zeros(n, 2); talbot_Sz = zeros(n, 2);

for b = 1:numel(talbot_beta)
    for idx = 1:n
        psicoeff = solve_steady(2048, talbot_beta(b), 1/invPe(idx), 0, 0, ...
                                'Ladaptive', true);
        Q = order_matrix(psicoeff, 'type', 'xy');
        [talbot_Sy(idx,b), talbot_Sz(idx,b), talbot_Sx(idx,b), ~, ~] = order_parameters(Q);
    end
end
talbot_r = 0.5*(talbot_Sz + talbot_Sx - talbot_Sy);

% Test: fp_steady (beta != 1 only, beta = 0.9)
result = fp_steady(1./invPe, 0, 0, 3.8674e-07, 1.0, 0.9, ...
    'verbose', true, ...
    'Ladaptive', true, 'Lmax', 2048);

talbot_fp_Sx = result.Sx(:);
talbot_fp_Sy = result.Sy(:);
talbot_fp_Sz = result.Sz(:);
talbot_fp_r  = 0.5*(talbot_fp_Sz + talbot_fp_Sx - talbot_fp_Sy);

%% Save (plain matrices only -> readable with scipy.io.loadmat)
outfile = fullfile(dataPath, "spectral_validation_data.mat");
save(outfile, '-v7', ...
     'ferec_Pe', 'ferec_t', 'ferec_Sxx', 'ferec_Sxz', 'ferec_Szz', 'ferec_Lmax', ...
     'invPe', 'talbot_beta', 'talbot_Sx', 'talbot_Sy', 'talbot_Sz', 'talbot_r', ...
     'talbot_fp_Sx', 'talbot_fp_Sy', 'talbot_fp_Sz', 'talbot_fp_r');
fprintf('Saved data to %s\n', outfile);