clc
clear
close all

addpath(genpath('src/'));
run('src/config.m');

set(groot, 'defaultTextInterpreter', 'latex');
set(groot, 'defaultAxesTickLabelInterpreter', 'latex');
set(groot, 'defaultLegendInterpreter', 'latex');

betaVal = 1.0;
sr = 10.0;

LmaxList = [16, 32, 64, 128, 256, 512, 1024, 2048];
nL = numel(LmaxList);

t_xz = zeros(nL,1);
t_yz = zeros(nL,1);
ndof = zeros(nL,1);  % matrix size, often more meaningful than Lmax for scaling plots
t_xzo = zeros(nL,1);
t_mz = zeros(nL,1);
ndofo = zeros(nL,1);  % matrix size, often more meaningful than Lmax for scaling plots
ndofm = zeros(nL,1);  % matrix size, often more meaningful than Lmax for scaling plots

for k = 1:nL
    Lmax = LmaxList(k);
    fprintf('Lmax = %d (%d/%d)\n', Lmax, k, nL);

    [L2, Gxz, iLy, Gyz, iLx] = build_matrix(Lmax, 'store', false);

    % Lagrange multiplier constraint
    c = sparse(1,1,(4*pi)^0.5, size(L2,1), 1);
    b = zeros(size(L2,1)+1,1);
    b(1) = 1;

    % --- xz-shear ---
    A = [0, c';
         c, -L2 - sr*(betaVal*Gxz + 0.5*(1-betaVal)*iLy)];
    f = @() A \ b;
    t_xz(k) = timeit(f);
    ndof(k) = nnz(A);

    % --- yz-shear ---
    A = [0, c';
         c, -L2 - sr*(betaVal*Gyz - 0.5*(1-betaVal)*iLx)];
    f = @() A \ b;
    t_yz(k) = timeit(f);


    % --- mz-shear ---
    A = [0, c';
         c, -L2 ...
         - sr*(betaVal*Gxz + 0.5*(1-betaVal)*iLy) ...
         - 0*(betaVal*Gyz - 0.5*(1-betaVal)*iLx)];
    A= sparse(A);
    f = @() A \ b;
    t_mz(k) = timeit(f);
    ndofm(k) = nnz(A);

    [L2, G, iLy, W] = build_matrix_old(Lmax, 'store', false);
    c = sparse(1,1,(4*pi)^0.5, size(L2,1), 1);
    b = zeros(size(L2,1)+1,1);
    b(1) = 1;
    % --- xz-shear ---
    A = [0, c';
         c, -L2 - sr*(betaVal*G + 0.5*(1-betaVal)*iLy)];
    f = @() A \ b;
    t_xzo(k) = timeit(f);
    ndofo(k) = nnz(A);
end

%% Plot
figure;
loglog(LmaxList, t_xz, 'o-', 'LineWidth', 1.5, 'DisplayName', 'xz-shear');
hold on;
loglog(LmaxList, t_yz, 's-', 'LineWidth', 1.5, 'DisplayName', 'yz-shear');
loglog(LmaxList, t_xzo, 'o-', 'LineWidth', 1.5, 'DisplayName', 'xzo-shear');
loglog(LmaxList, t_mz, 's-', 'LineWidth', 1.5, 'DisplayName', 'mz-shear');
xlabel('L_{max}');
ylabel('Solve time (s)');
title(sprintf('Backslash solve time vs L_{max} (\\beta = %.2g, sr = %.2g)', betaVal, sr));
legend('Location', 'northwest');
grid on;

figure;
loglog(ndof, t_xz, 'o-', 'LineWidth', 1.5, 'DisplayName', 'xz-shear');
hold on;
loglog(ndof, t_yz, 's-', 'LineWidth', 1.5, 'DisplayName', 'yz-shear');
loglog(ndofo, t_xzo, 'o-', 'LineWidth', 1.5, 'DisplayName', 'xzo-shear');
loglog(ndofm, t_mz, 's-', 'LineWidth', 1.5, 'DisplayName', 'mz-shear');
xlabel('ndof');
ylabel('Solve time (s)');
title(sprintf('Backslash solve time vs ndofs (\\beta = %.2g, sr = %.2g)', betaVal, sr));
legend('Location', 'northwest');
grid on;