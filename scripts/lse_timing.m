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
b00 = (4*pi)^0.5;


labels = cell(7,1);
Dus = cell(7,1);

Dus{1} = [0,0,0; 0,0,0; 1,0,0]; % xz-shear
labels{1} = "xz-shear (3D)";
Dus{2} = [0,0,0; 1,0,0; 0,0,0]; % xy-shear
labels{2} = "xy-shear (3D)";
Dus{3} = [0,0,0; 0,0,0; 0,1,0]; % yz-shear
labels{3} = "yz-shear (3D)";
Dus{4} = [1,0,0;0,-1,0; 0,0,0]; % xy-extension
labels{4} = "xy-planar (3D)";
Dus{5} = [1,0,0; 0,0,0;0,0,-1]; % xz-extension
labels{5} = "xz-planar (3D)";

Dus{6} = [0,0;1,0]; % xz-shear
labels{6} = "shear (2D)";
Dus{7} = [1,0;0,-1]; % xz-extension
labels{7} = "planar (2D)";


LmaxList = [16, 32, 64, 128, 256, 512, 1024, 2048];
nL = numel(LmaxList);
nD = numel(Dus);

ts = zeros(nD, nL,1);
ndof = zeros(nD, nL,1);  % matrix size, often more meaningful than 
                         % Lmax for scaling plots

for k = 1:nL
    Lmax = LmaxList(k);
    fprintf('Lmax = %d (%d/%d)\n', Lmax, k, nL);

    ops = build_operators(Lmax, 'store', false);

    for i = 1:nD
        flow = FlowInterface(Dus{i}, ops);
        A = flow.jacobian(0, 1.0/sr, betaVal);
    
        x = A(2:end,1)*b00;
        A = A(2:end,2:end);
        f = @() A \ x;
        ts(i,k) = timeit(f);
        ndof(i,k) = nnz(A);

    end
end

%% Plot
figure;
hold on;
for i = 1:nD
    plot(LmaxList, ts(i,:), 'o-', 'LineWidth', 1.5, ...
           'DisplayName', labels{i});
end
xscale('log'); yscale('log');
xlabel('$L_{max}$');
ylabel('Solve time (s)');
title(sprintf('Backslash solve time vs $L_{max}$ ($\\beta = %.2g, \\mathit{Pe} = %.2g$)', betaVal, sr));
legend('Location', 'northwest');
grid on;

figure;
hold on;
for i = 1:nD
    plot(ndof(i,:), ts(i,:), 'o-', 'LineWidth', 1.5, ...
           'DisplayName', labels{i});
end
xscale('log'); yscale('log');
xlabel('ndof');
ylabel('Solve time (s)');
title(sprintf('Backslash solve time vs ndofs ($\\beta = %.2g, \\mathit{Pe} = %.2g$)', betaVal, sr));
legend('Location', 'northwest');
grid on;