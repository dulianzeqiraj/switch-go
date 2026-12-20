function sw_say(fid, fmt, varargin)
%SW_SAY  Print a formatted line to the screen and to an open log file.
%   SW_SAY(FID, FMT, ...) formats with sprintf(FMT, ...), appends a newline,
%   and writes the text to standard output and to the file identifier FID.
txt = sprintf(fmt, varargin{:});
fprintf(1, '%s\n', txt);
if fid > 0
    fprintf(fid, '%s\n', txt);
end
end
