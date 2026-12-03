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

fig = figure(1);
clf

W = 3.0;
fig.Units = 'inches';
fig.Position = [1 1 W 2];
fig.PaperUnits = 'inches';
fig.PaperSize = [W fig.Position(4)];
fig.PaperPosition = [0 0 W fig.Position(4)];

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
    ax(k).TickLabelInterpreter = 'latex';
    ax(k).FontSize = 8;
    ylabel(label(k), 'FontSize', 10);
end
set(ax(1:end-1), 'XTickLabel', []);
xlabel(ax(end), '$t \cdot {Pe}$', 'Interpreter', 'latex', 'FontSize', 10)

for idx = 1:length(Pe)

    % Reference data
    refdata = readmatrix(reffilea11+Pe(idx)+".csv");
    plot(ax(1),refdata(:,1),refdata(:,2)-1/3,'ko','MarkerFaceColor','k','MarkerSize',3);
    refdata = readmatrix(reffilea12+Pe(idx)+".csv");
    plot(ax(2),refdata(:,1),refdata(:,2),'ko','MarkerFaceColor','k','MarkerSize',3);
    refdata = readmatrix(reffilea22+Pe(idx)+".csv");
    plot(ax(3),refdata(:,1),refdata(:,2)-1/3,'ko','MarkerFaceColor','k','MarkerSize',3);

    % Find Lmax
    Du = [0,0,0;0,0,0;Pe(idx),0,0];
    psi0coeff = solve_steady(2048, 1.0, Du, 'Ladaptive', true);
    [Lmax,~] = lmdx(size(psi0coeff,1));
    

    % Solve unsteady
    psi0coeff = solve_steady(Lmax, 1.0, [0,0,0;0,0,0;0,0,0], ...
        'store', false);
    t = t./Pe(idx);  % Rescaled time
    [t, psicoeff] = solve_unsteady(t, psi0coeff, 1.0, 1.0, Du);
    t = t.*Pe(idx);

    Q = order_matrix(psicoeff, 'type', 'xy');

    plot(ax(1), t, Q(:,1), 'r','LineWidth',1.0,'LineStyle',lstyle(idx));
    plot(ax(2), t, Q(:,4), 'g','LineWidth',1.0,'LineStyle',lstyle(idx));
    plot(ax(3), t, Q(:,2), 'b','LineWidth',1.0,'LineStyle',lstyle(idx));
end

yl = ylim(ax(2));  % No three digit tick labels
ax(2).YTick = ceil(yl(1)*10)/10 : 0.1 : floor(yl(2)*10)/10;

labelAx = axes(gcf, ...
    'Position', [0 0 1 1], ...
    'Visible', 'off', ...
    'Units', 'normalized');

labelH = 0.12;                 % inches reserved for the label strip (12 pt text is ~0.17 in)
H = fig.Position(4);           % figure height in inches (3 for fig. 1, 2 for fig. 2)
tl.OuterPosition = [0 0 1 1 - labelH/H];   % shrink the tiles away from the top
annotation(fig, 'textbox', [0 1 - labelH/H-0.01 0.3 labelH/H], ...
    'String', '(a)', 'Interpreter', 'none', ...
    'FontName', 'Helvetica', 'FontSize', 12, ...
    'EdgeColor', 'none', 'Margin', 0, ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle');

print(fig,outputPath+"spectral_validation-ferec.pdf", ...
    '-dpdf','-painters');


%% Comparison with: Talbot et al, Phys. Rev. E 110, 044143 (2024).
invPe = logspace(-3,0,30);
label = ["$s$", "$r$"];
reffiles = '../validation/refdata_talbot2024_webplotditigizer-s_b=';
reffiler = '../validation/refdata_talbot2024_webplotditigizer-r_b=';

fig = figure(2);
clf

W = 3.0;
fig.Units = 'inches';
fig.Position = [1 1 W 2];
fig.PaperUnits = 'inches';
fig.PaperSize = [W fig.Position(4)];
fig.PaperPosition = [0 0 W fig.Position(4)];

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
    ax(k).TickLabelInterpreter = 'latex';
    ax(k).FontSize = 8;
    ylabel(label(k), 'FontSize', 10);
    xlim([0,1])
end
xlabel(ax(end), '$1 / {Pe}$', 'Interpreter', 'latex', 'FontSize', 10)

% Reference data
refdata = readmatrix(reffiles+"0.9.csv");
plot(ax(1), refdata(:,1),refdata(:,2), 'ko', 'MarkerFaceColor', 'k','MarkerSize',3)
refdata = readmatrix(reffiles+"1.0.csv");
plot(ax(1), refdata(:,1),refdata(:,2), 'ko', 'MarkerFaceColor', 'k','MarkerSize',3)

refdata = readmatrix(reffiler+"0.9.csv");
plot(ax(2), refdata(:,1),refdata(:,2), 'ko', 'MarkerFaceColor', 'k','MarkerSize',3)
refdata = readmatrix(reffiler+"1.0.csv");
plot(ax(2), refdata(:,1),refdata(:,2), 'ko', 'MarkerFaceColor', 'k','MarkerSize',3)

% Test: solve_steady (slow for this!)
S = zeros(size(invPe));
R = zeros(size(invPe));
for idx = 1:length(invPe)
    Du = [0,0,0;0,0,0;1/invPe(idx),0,0];
    psicoeff = solve_steady(1024, 0.9, Du, ...
                            'Ladaptive', true);
    Q = order_matrix(psicoeff, 'type', 'xy');
    [~, ~, ~, S(idx), R(idx)] = order_parameters(Q);
end
plot(ax(1), invPe, S, 'r', 'LineWidth', 1.0)
plot(ax(2), invPe, R, 'r', 'LineWidth', 1.0)


for idx = 1:length(invPe)
    Du = [0,0,0;0,0,0;1/invPe(idx),0,0];
    psicoeff = solve_steady(1024, 1.0, Du, ...
                            'Ladaptive', true);
    Q = order_matrix(psicoeff, 'type', 'xy');
    [~, ~, ~, S(idx), R(idx)] = order_parameters(Q);
end
plot(ax(1), invPe, S, 'r', 'LineWidth', 1.0)
plot(ax(2), invPe, R, 'r', 'LineWidth', 1.0)

% % Test: fp_steady (beta != 1 only)
% Du = repmat([0,0,0;0,0,0;0,0,0],1,1,length(invPe));
% Du(3,1,:) = 1./invPe;
% result = fp_steady(Du, 3.8674e-07, 1.0, 1.0, 0.9, ...
%     'verbose', true, ...
%     'Ladaptive', true, 'Lmax', 1024);
% [~, ~, ~, S, R] = order_parameters(result.Q);
% plot(ax(1), invPe, S, 'g--', 'LineWidth', 1.5)
% plot(ax(2), invPe, R,'g--','LineWidth',1.5)

labelAx = axes(gcf, ...
    'Position', [0 0 1 1], ...
    'Visible', 'off', ...
    'Units', 'normalized');

labelH = 0.12;                 % inches reserved for the label strip (12 pt text is ~0.17 in)
H = fig.Position(4);           % figure height in inches (3 for fig. 1, 2 for fig. 2)
tl.OuterPosition = [0 0 1 1 - labelH/H];   % shrink the tiles away from the top
annotation(fig, 'textbox', [0 1 - labelH/H-0.01 0.3 labelH/H], ...
    'String', '(b)', 'Interpreter', 'none', ...
    'FontName', 'Helvetica', 'FontSize', 12, ...
    'EdgeColor', 'none', 'Margin', 0, ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle');

print(fig,outputPath+"spectral_validation-talbot.pdf", ...
    '-dpdf','-painters');