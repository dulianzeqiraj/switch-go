function s = sw_uchar(code)
%SW_UCHAR  One Unicode character as a string for text objects, in GNU Octave and in MATLAB.
%   s = SW_UCHAR(code) returns the character with the code point code (a number below 65536) or with one of the
%   names 'endash' (U+2013), 'prime' (U+2032), 'minus' (U+2212), 'times' (U+00D7), 'ge' (U+2265),
%   'rarrow' (U+2192), 'll' (U+226A).
%   Octave stores strings as UTF-8 bytes, so the character is returned as its UTF-8 byte sequence; MATLAB stores
%   characters as UTF-16 code units, so it is returned as char(code).
if ischar(code)
    switch code
        case 'endash', code = 8211;
        case 'prime', code = 8242;
        case 'minus', code = 8722;
        case 'times', code = 215;
        case 'ge', code = 8805;
        case 'rarrow', code = 8594;
        case 'll', code = 8810;
        otherwise, error('sw_uchar:name', 'unknown character name %s', code);
    end
end
if code < 0 || code > 65535 || code ~= round(code)
    error('sw_uchar:code', 'code point out of range');
end
if exist('OCTAVE_VERSION', 'builtin') == 0
    s = char(code);
    return;
end
if code < 128
    b = code;
elseif code < 2048
    b = [192 + floor(code / 64), 128 + mod(code, 64)];
else
    b = [224 + floor(code / 4096), 128 + mod(floor(code / 64), 64), 128 + mod(code, 64)];
end
s = char(b);
end
