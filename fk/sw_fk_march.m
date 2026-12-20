function H = sw_fk_march(B, c, dts, Q)
%SW_FK_MARCH Coupled implicit march of the section B from the state c under the abstraction Q (m2/d, one value per
%   step) over the steps dts (days); a step that fails is halved. The seawater fraction of the pumped water,
%   o' c, is recorded at the end of every step of dts, so that marches on the same steps can be subtracted.
%   Fields: t (days, end of each step), y (pumped fraction), cEnd (final state), halved (number of halvings),
%   it (largest number of Newton iterations of a step).
s = B.s; op = B.op; n = numel(dts);
H.t = cumsum(dts(:))'; H.y = zeros(1, n); H.halved = 0; H.it = 0;
for i = 1:n
    left = dts(i); dt = dts(i);
    while left > 1e-12 * dts(i)
        dt = min(dt, left);
        [c1, in] = vdt_step(s, op, c, dt, Q(i), c);
        if ~(in.ok && all(isfinite(c1)))
            dt = dt / 2; H.halved = H.halved + 1;
            if dt < 1e-4 * dts(i), error('sw:fk', 'step %d of the march failed', i); end
            continue
        end
        c = c1; left = left - dt; H.it = max(H.it, in.it);
    end
    H.y(i) = B.o' * c;
end
H.cEnd = c;
end
