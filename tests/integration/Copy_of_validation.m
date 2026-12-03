clc
clear
close all

addpath(genpath('src/'));
run('src/config.m');

set(groot, 'defaultTextInterpreter', 'latex');
set(groot, 'defaultAxesTickLabelInterpreter', 'latex');
set(groot, 'defaultLegendInterpreter', 'latex');

%% Comparison with: Férec et al, JNNFM 155, 20-29 (2008).
t = 0:0.1:30;
Pe = [1, 10, 100, 1000];
lstyle = ["-", "-", "-", "-"];
label = ["$S_{xx}$", "$S_{xz}$", "$S_{zz}$"];
reffilea11 = "../validation/refdata_ferec2008_webplotdigitizer-a11_Pe=";
reffilea12 = "../validation/refdata_ferec2008_webplotdigitizer-a12_Pe=";
reffilea22 = "../validation/refdata_ferec2008_webplotdigitizer-a22_Pe=";

figure(1)
clf
tl = tiledlayout(3, 1);
tl.TileSpacing = 'compact';
tl.Padding = 'compact';

ax = gobjects(3, 1);
for k = 1:3
    ax(k) = nexttile;
    hold on;
    box(ax(k), 'on');
    ax(k).Layer = 'top';
    ax(k).LineWidth = 0.75;
    ax(k).Toolbar.Visible = 'off';
    ylabel(label(k), 'FontSize', 16);
end
set(ax(1:end-1), 'XTickLabel', []);
xlabel(tl, '$t \cdot {Pe}$', 'Interpreter', 'latex', 'FontSize', 16)

for idx = 1:length(Pe)

    % Reference data
    refdata = readmatrix(reffilea11+Pe(idx)+".csv");
    plot(ax(1),refdata(:,1),refdata(:,2)-1/3,'ko','MarkerFaceColor','k');
    refdata = readmatrix(reffilea12+Pe(idx)+".csv");
    plot(ax(2),refdata(:,1),refdata(:,2),'ko','MarkerFaceColor','k');
    refdata = readmatrix(reffilea22+Pe(idx)+".csv");
    plot(ax(3),refdata(:,1),refdata(:,2)-1/3,'ko','MarkerFaceColor','k');

    % Find Lmax
    psi0coeff = solve_steady(2048, 1.0, Pe(idx), 0, 0, 'Ladaptive', true);
    [Lmax, ~] = size(psi0coeff);
    Lmax = 2*(Lmax)^0.5-2;

    % Solve unsteady
    psi0coeff = solve_steady(Lmax, 1.0, 0, 0, 0);
    t = t./Pe(idx);  % Rescaled time
    [t, psicoeff] = solve_unsteady(t, psi0coeff, Lmax, 1.0, Pe(idx), 0, 0, 1);
    t = t.*Pe(idx);

    Q = order_matrix(psicoeff, 'type', 'xy');
    
    plot(ax(1), t, Q(:,1), 'r','LineWidth',1.5,'LineStyle',lstyle(idx));
    plot(ax(2), t, Q(:,4), 'g','LineWidth',1.5,'LineStyle',lstyle(idx));
    plot(ax(3), t, Q(:,2), 'b','LineWidth',1.5,'LineStyle',lstyle(idx));
end

yl = ylim(ax(2));  % No three digit tick labels
ax(2).YTick = ceil(yl(1)*10)/10 : 0.1 : floor(yl(2)*10)/10;

labelAx = axes(gcf, ...
    'Position', [0 0 1 1], ...
    'Visible', 'off', ...
    'Units', 'normalized');

text(labelAx, -0.0, 1., '(a)', ...
    'Units', 'normalized', ...
    'Interpreter', 'latex', ...
    'FontSize', 20, ...
    'FontWeight', 'normal', ...
    'HorizontalAlignment', 'left', ...
    'VerticalAlignment', 'top', ...
    'Clipping', 'off');

set(gcf, 'Units', 'centimeters', 'Position', [5 5 14 10]);

exportgraphics(gcf,outputPath+"spectral_validation-ferec.pdf",'ContentType','vector');


%% Comparison with: Talbot et al, Phys. Rev. E 110, 044143 (2024).
invPe = logspace(-3,0,30);
label = ["$s$", "$r$"];
reffiles = '../validation/refdata_talbot2024_webplotditigizer-s_b=';
reffiler = '../validation/refdata_talbot2024_webplotditigizer-r_b=';

figure(2)
clf
tl = tiledlayout(2, 1);
tl.TileSpacing = 'compact';
tl.Padding = 'compact';

ax = gobjects(2, 1);
for k = 1:2
    ax(k) = nexttile;
    hold on;
    box(ax(k), 'on');
    ax(k).Layer = 'top';
    ax(k).LineWidth = 0.75;
    ax(k).Toolbar.Visible = 'off';
    ylabel(label(k), 'FontSize', 16);
    xlim([0,1])
end
xlabel(tl, '$1 / {Pe}$', 'Interpreter', 'latex', 'FontSize', 16)

% Reference data
refdata = readmatrix(reffiles+"0.9.csv");
plot(ax(1), refdata(:,1),refdata(:,2), 'ko', 'MarkerFaceColor', 'k')
refdata = readmatrix(reffiles+"1.0.csv");
plot(ax(1), refdata(:,1),refdata(:,2), 'ko', 'MarkerFaceColor', 'k')

refdata = readmatrix(reffiler+"0.9.csv");
plot(ax(2), refdata(:,1),refdata(:,2), 'ko', 'MarkerFaceColor', 'k')
refdata = readmatrix(reffiler+"1.0.csv");
plot(ax(2), refdata(:,1),refdata(:,2), 'ko', 'MarkerFaceColor', 'k')

% Test: solve_steady (slow for this!)
Sz = zeros(size(invPe));
Sy = zeros(size(invPe));
Sx = zeros(size(invPe));
for idx = 1:length(invPe)
    psicoeff = solve_steady(2048, 0.9, 1/invPe(idx), 0, 0, ...
                            'Ladaptive', true);
    Q = order_matrix(psicoeff, 'type', 'xy');
    [Sy(idx), Sz(idx), Sx(idx), ExtChi, ExtTheta] = order_parameters(Q);
end
plot(ax(1), invPe, Sz, 'r', 'LineWidth', 1.5)
plot(ax(2), invPe, 0.5*(Sz+Sx-Sy), 'r', 'LineWidth', 1.5)

Sz = zeros(size(invPe));
for idx = 1:length(invPe)
    psicoeff = solve_steady(2048, 1.0, 1/invPe(idx), 0, 0, ...
                            'Ladaptive', true);
    Q = order_matrix(psicoeff, 'type', 'xy');
    [Sy(idx), Sz(idx), Sx(idx), ExtChi, ExtTheta] = order_parameters(Q);
end
plot(ax(1), invPe, Sz, 'r', 'LineWidth', 1.5)
plot(ax(2), invPe, 0.5*(Sz+Sx-Sy), 'r', 'LineWidth', 1.5)

% Test: fp_steady (beta != 1 only)
result = fp_steady(1./invPe, 0, 0, 3.8674e-07, 1.0, 0.9, ...
    'verbose', true, ...
    'Ladaptive', true, 'Lmax', 2048);
plot(ax(1), invPe, result.Sz, 'r', 'LineWidth', 1.5)
plot(ax(2), invPe, 0.5*(result.Sz+result.Sx-result.Sy),'r','LineWidth',1.5)

labelAx = axes(gcf, ...
    'Position', [0 0 1 1], ...
    'Visible', 'off', ...
    'Units', 'normalized');

text(labelAx, -0.0, 1., '(b)', ...
    'Units', 'normalized', ...
    'Interpreter', 'latex', ...
    'FontSize', 20, ...
    'FontWeight', 'normal', ...
    'HorizontalAlignment', 'left', ...
    'VerticalAlignment', 'top', ...
    'Clipping', 'off');

set(gcf, 'Units', 'centimeters', 'Position', [5 5 14 10]);

exportgraphics(gcf,outputPath+"spectral_validation-talbot.pdf",'ContentType','vector');