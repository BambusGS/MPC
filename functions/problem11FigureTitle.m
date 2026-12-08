function titleText = problem11FigureTitle(result, extraText)
    titleText = sprintf("P11 | %s model | %s MPC", char(result.model), char(result.controller));
    if nargin >= 2 && strlength(string(extraText)) > 0
        titleText = sprintf("%s | %s", titleText, char(string(extraText)));
    end
end
