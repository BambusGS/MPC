function p12_save_fig(fig, file)
% P12_SAVE_FIG  Save a figure as PNG (works in MATLAB and Octave).
    folder = fileparts(file);
    if ~isempty(folder) && ~exist(folder, 'dir'), mkdir(folder); end
    print(fig, file, '-dpng', '-r150');
end
