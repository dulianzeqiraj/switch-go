function e = sw_vd_grade(pts, hpt, hmax, r)
%SW_VD_GRADE  Cell edges through the points pts with spacing hpt(k) at pts(k), growing by the ratio r up to hmax.
%   e = SW_VD_GRADE(pts, hpt, hmax, r): pts sorted (first and last are the ends of the axis), hpt the spacing
%   wanted next to each point. Every point of pts is an edge, so that material interfaces fall on cell faces.
e = pts(1);
for k = 1:numel(pts) - 1
    p = pts(k); q = pts(k + 1); h = hpt(k); g = hpt(k + 1);
    L = []; Rr = []; x = p; y = q;
    while (y - x) > 1.5 * max(min(h, hmax), min(g, hmax))
        if h <= g
            x = x + h; L(end + 1) = x; h = min(h * r, hmax);
        else
            y = y - g; Rr(end + 1) = y; g = min(g * r, hmax);
        end
    end
    e = [e, L, fliplr(Rr), q];
end
e = unique(e);
end
