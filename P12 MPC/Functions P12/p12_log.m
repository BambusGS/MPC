function p12_log(fid, varargin)
% P12_LOG  Print to the command window and to the results file.
    fprintf(varargin{:});
    if fid > 0, fprintf(fid, varargin{:}); end
end
