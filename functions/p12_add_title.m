function p12_add_title(fig, ttl)
% P12_ADD_TITLE  Figure title: sgtitle in MATLAB, annotation fallback in Octave.
    if exist('sgtitle', 'file') || exist('sgtitle', 'builtin')
        sgtitle(fig, ttl);
    else
        annotation(fig, 'textbox', [0 0.955 1 0.04], 'String', ttl, ...
                   'EdgeColor', 'none', 'HorizontalAlignment', 'center', ...
                   'FontWeight', 'bold');
    end
end
