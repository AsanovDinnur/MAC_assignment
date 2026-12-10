function save_fig(fig, name)
%SAVE_FIG  Save a figure as <current folder>/figures/<name>.png (150 dpi).
outDir = fullfile(pwd, 'figures');
if ~isfolder(outDir), mkdir(outDir); end
print(fig, fullfile(outDir, [name '.png']), '-dpng', '-r150');
end
