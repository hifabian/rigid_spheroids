clc
clear
close all

addpath(genpath('src/'));
run('src/config.m');

set(groot, 'defaultTextInterpreter', 'latex');
set(groot, 'defaultAxesTickLabelInterpreter', 'latex');
set(groot, 'defaultLegendInterpreter', 'latex');

%% Simple shear flow
Pe = [1e1, 1e3, 1e5];
l = load(dataPath+"convergence_shear_steady.mat").l;
errs = load(dataPath+"convergence_shear_steady.mat").errs;
errsl2 = load(dataPath+"convergence_shear_steady.mat").errsl2;

fig = figure(1);
hold on;

W = 3.0;
fig.Units = 'inches';
fig.Position = [1 1 W 2];
fig.PaperUnits = 'inches';
fig.PaperSize = [W fig.Position(4)];
fig.PaperPosition = [0 0 W fig.Position(4)];

ax = gca;
set(ax, 'Layer', 'top', 'LineWidth', 0.75, 'Box', 'on');

ax.TickLabelInterpreter = 'latex';
ax.LabelFontSizeMultiplier = 1;     % axis labels keep exactly the size you pass below
ax.FontSize = 8;

ylim([1e-16, 1])
xlim([0, 1000])
yscale('log');
ylabel("$\| \psi_\mathrm{ref}-\psi_{\ell_\mathrm{max}} \| \,/\, " + ...
       "\| \psi_\mathrm{ref} \|$", 'FontSize', 10)
xlabel('$\ell_\mathrm{max}$', 'FontSize', 10, 'Interpreter', 'latex')

for idx = 1:length(Pe)
    h1 = plot(l, errs(idx,:), 'LineWidth', 1.0, ...
        'DisplayName', sprintf('${Pe} = 10^{%d}$', log10(Pe(idx))));
    plot(l, errsl2(idx,:), '--', 'LineWidth', 1.0, 'Color', h1.Color, ...
        'HandleVisibility', 'off');
end

lgd = legend('show', ...
    'Interpreter', 'latex', ...
    'Location', 'northeast', ...
    'FontSize', 10);
lgd.ItemTokenSize = [15 9];

labelH = 0.12;                 % inches reserved for the label strip (12 pt text is ~0.17 in)
H = fig.Position(4);           % figure height in inches (3 for fig. 1, 2 for fig. 2)
ax.OuterPosition = [0.05 0 1 1 - labelH/H];   % shrink the tiles away from the top
annotation(fig, 'textbox', [0 1 - labelH/H-0.01 0.3 labelH/H], ...
    'String', '(a)', 'Interpreter', 'none', ...
    'FontName', 'Helvetica', 'FontSize', 12, ...
    'EdgeColor', 'none', 'Margin', 0, ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle');

print(fig,outputPath+"convergence_simple-shear.pdf", ...
    '-dpdf','-painters');


%% Planar extension flow
Pe = [1e0, 1e2, 1e4];
l = load(dataPath+"convergence_extension_steady.mat").l;
errs = load(dataPath+"convergence_extension_steady.mat").errs;
errsl2 = load(dataPath+"convergence_extension_steady.mat").errsl2;

fig = figure(2);
hold on;

W = 3.0;
fig.Units = 'inches';
fig.Position = [1 1 W 2];
fig.PaperUnits = 'inches';
fig.PaperSize = [W fig.Position(4)];
fig.PaperPosition = [0 0 W fig.Position(4)];

ax = gca;
set(ax, 'Layer', 'top', 'LineWidth', 0.75, 'Box', 'on');

ax.TickLabelInterpreter = 'latex';
ax.LabelFontSizeMultiplier = 1;     % axis labels keep exactly the size you pass below
ax.FontSize = 8;

ylim([1e-16, 1e3])
xlim([0, 1000])
yscale('log');
ylabel("$\| \psi_\mathrm{ref}-\psi_{\ell_\mathrm{max}} \| \,/\, " + ...
       "\| \psi_\mathrm{ref} \|$", 'FontSize', 10)
xlabel('$\ell_\mathrm{max}$', 'FontSize', 10, 'Interpreter', 'latex')

for idx = 1:length(Pe)
    h1 = plot(l, errs(idx,:), 'LineWidth', 1.0, ...
        'DisplayName', sprintf('${Pe} = 10^{%d}$', log10(Pe(idx))));
    plot(l, errsl2(idx,:), '--', 'LineWidth', 1.0, 'Color', h1.Color, ...
        'HandleVisibility', 'off');
end

lgd = legend('show', ...
    'Interpreter', 'latex', ...
    'Location', 'northeast', ...
    'FontSize', 10);
lgd.ItemTokenSize = [15 9];

labelH = 0.12;                 % inches reserved for the label strip (12 pt text is ~0.17 in)
H = fig.Position(4);           % figure height in inches (3 for fig. 1, 2 for fig. 2)
ax.OuterPosition = [0.05 0 1 1 - labelH/H];   % shrink the tiles away from the top
annotation(fig, 'textbox', [0 1 - labelH/H-0.01 0.3 labelH/H], ...
    'String', '(b)', 'Interpreter', 'none', ...
    'FontName', 'Helvetica', 'FontSize', 12, ...
    'EdgeColor', 'none', 'Margin', 0, ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle');


print(gcf,outputPath+"convergence_planar-extension.pdf", ...
    '-dpdf','-painters');