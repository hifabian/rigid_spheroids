[L2, G, iLy, W] = build_matrix(16, "store", false);


fig = figure('Color','w');
tiledlayout(1,4,'TileSpacing','compact','Padding','compact');

Ws = 6.1;
fig.Units = 'inches';
fig.Position = [1 1 Ws 2];
fig.PaperUnits = 'inches';
fig.PaperSize = [Ws fig.Position(4)];
fig.PaperPosition = [0 0 Ws fig.Position(4)];

M = {L2,G,iLy,W};
titles = {'$\mathbf{L^2}$','$\mathbf{\Gamma}$','$\mathbf{L_y}$','$\mathbf{\Omega_p}$'};

for i = 1:4
    ax = nexttile;
    spy(M{i},'k',4);
    title(titles{i},'Interpreter','latex','FontSize',12, 'FontName', 'Helvetica');
    set(gca,'FontSize',11,'Box','on','FontName', 'Helvetica');
    ax.XTick = [];
    ax.YTick = [];
end

print(gcf,'outputs/sparse_matrices.pdf','-dpdf','-painters');