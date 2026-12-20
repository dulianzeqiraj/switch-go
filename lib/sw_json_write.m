function sw_json_write(fname, s)
%SW_JSON_WRITE  Write a struct to a JSON file with stable field order.
%   SW_JSON_WRITE(FNAME, S) encodes S with jsonencode (fields keep the order in
%   which they were created; non-finite numbers become null), indents objects
%   by two spaces per level (numeric arrays stay on one line) and writes the
%   text to FNAME.
txt = jsonencode(s);
out = indent_json(txt);
fid = fopen(fname, 'w');
if fid < 0
    error('sw_json_write: cannot open %s', fname);
end
fprintf(fid, '%s\n', out);
fclose(fid);
end

function out = indent_json(txt)
n = numel(txt);
depth = 0;
stack = blanks(0);
instr = false;
esc = false;
parts = cell(1, n);
np = 0;
start = 1;
for i = 1:n
    ch = txt(i);
    if instr
        if esc
            esc = false;
        elseif ch == '\'
            esc = true;
        elseif ch == '"'
            instr = false;
        end
        continue
    end
    if ch == '"'
        instr = true;
    elseif ch == '{' || ch == '['
        stack(end + 1) = ch;
        if ch == '{'
            depth = depth + 1;
            np = np + 1;
            parts{np} = [txt(start:i), char(10), repmat(' ', 1, 2 * depth)];
            start = i + 1;
        end
    elseif ch == '}' || ch == ']'
        if ch == '}'
            depth = depth - 1;
            np = np + 1;
            parts{np} = [txt(start:i-1), char(10), repmat(' ', 1, 2 * depth), '}'];
            start = i + 1;
        end
        stack(end) = [];
    elseif ch == ',' && ~isempty(stack) && stack(end) == '{'
        np = np + 1;
        parts{np} = [txt(start:i), char(10), repmat(' ', 1, 2 * depth)];
        start = i + 1;
    end
end
np = np + 1;
parts{np} = txt(start:end);
out = [parts{1:np}];
end
