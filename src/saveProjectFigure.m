function saveProjectFigure(fig, outputDir, name)
%SAVEPROJECTFIGURE Export a reproducible, readable PNG without closing figures.
if ~isfolder(outputDir), mkdir(outputDir); end
set(fig,'Color','w');
axs = findall(fig,'Type','axes');
set(axs,'FontSize',11,'LineWidth',1);
exportgraphics(fig,fullfile(outputDir,[name '.png']),'Resolution',160);
end
