function T = sw_vd_tangent(S, c0, dts, Qs, dQ, O, opt)
%SW_VD_TANGENT  Coupled march along a base rate path with the tangent (linearised) model carried alongside.
%   T = SW_VD_TANGENT(S, c0, dts, Qs, dQ, O, opt) marches the variable-density model of the section S from c0
%   over the steps dts (d) with the base pumping Qs (m2/d per step) and propagates, at the realised flow of every
%   step, the exact linearisation of the step map for the rate perturbations dQ (nt x ncol, m2/d per step):
%       K_k [x_k; y_k] = [St_k .* x_{k-1}; 0] + gQ_k dQ(k, :)      (sw_vd_jac),
%   so that x_k = dc_k / d(epsilon) for the rate path Qs + epsilon dQ at epsilon = 0.
%   O (N x no): observation functionals (for example the pumped water S.op.w and monitoring screens).
%   opt (optional struct): keep = index of one column whose full tangent field is stored at every step (T.X);
%   cut = [k n1]: after step k only the first n1 columns are carried on (the others are NaN in T.y).
%   T.c (no x nt) observations of the base march; T.y (nt x ncol x no) tangent observations; T.cend the final
%   state; T.it the Newton iterations per step.
if nargin < 7, opt = struct(); end
keep = 0; cut = [numel(dts) size(dQ, 2)];
if isfield(opt, 'keep'), keep = opt.keep; end
if isfield(opt, 'cut'), cut = opt.cut; end
s = S.s; op = S.op; N = op.N; nt = numel(dts); ncol = size(dQ, 2); no = size(O, 2);
T.c = zeros(no, nt); T.y = NaN(nt, ncol, no); T.it = zeros(1, nt);
if keep > 0, T.X = zeros(N, nt); end
c = c0(:); X = zeros(N, ncol); nc = ncol;
for k = 1:nt
    if k == cut(1) + 1, nc = cut(2); X = X(:, 1:nc); end
    cold = c;
    [c, in] = sw_vd_step(s, op, cold, dts(k), Qs(k), cold);
    if ~in.ok, error('sw:tangent', 'step %d did not converge', k); end
    T.it(k) = in.it;
    St = op.store / dts(k);
    if nc > 0
        [K, gQ] = sw_vd_jac(s, op, c, cold, dts(k), Qs(k));
        rhs = [bsxfun(@times, St, X); zeros(N, nc)] + gQ * dQ(k, 1:nc);
        [L, U, P, Qp] = lu(K);
        Z = Qp * (U \ (L \ (P * rhs)));
        X = Z(1:N, :);
        T.y(k, 1:nc, :) = reshape(X' * O, [1 nc no]);
        if keep > 0, T.X(:, k) = X(:, keep); end
    end
    T.c(:, k) = O' * c;
end
T.cend = c;
end
