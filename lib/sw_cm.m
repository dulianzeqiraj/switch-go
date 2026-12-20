function C = sw_cm(mom, zmax)
%SW_CM  Sharp brackets on the long-run gain of a completely monotone memory.
%   C = SW_CM(MOM, ZMAX) takes the n increments MOM(j+1) = S((j+1)h) - S(jh),
%   j = 0..n-1, of the step response S of a completely monotone kernel
%   k(t) = int exp(-t/tau) mu(dtau) whose memory times satisfy tau <= tau*,
%   and ZMAX = exp(-h/tau*). The increments are the moments
%   MOM(j+1) = int z^j dw(z) of a positive measure w on [0, ZMAX]
%   (z = exp(-h/tau), dw = tau (1 - z) dmu), and the gain is
%   gamma = int k = int f dw with f(z) = 1/(1-z). All derivatives of f are
%   positive on [0,1), so the classical Gauss, Radau and Lobatto rules built
%   on these moments bound gamma from both sides:
%     n = 2k   : lower = k-point Gauss rule, upper = Lobatto rule with nodes
%                0 and ZMAX and k-1 free nodes;
%     n = 2k+1 : lower = Radau rule with the node 0, upper = Radau rule with
%                the node ZMAX, k free nodes each.
%   C.lo, C.hi are the bounds, C.nodes_lo/hi and C.w_lo/hi the rules, and
%   C.aitken = MOM(1)/(1 - MOM(2)/MOM(1)) the single-exponential (Aitken /
%   Asaoka) extrapolation (n >= 2), which equals the 1-point Gauss rule.
%   C.rcond is the smallest reciprocal condition number of the linear
%   systems solved for the two rules (Hankel system of the free nodes and
%   Vandermonde system of the weights). When it is below 1e-12 the rules are
%   not determined to working precision (for example when the moments admit
%   no Gauss rule with real nodes); then C.singular is true and C.lo, C.hi,
%   C.nodes_lo/hi and C.w_lo/hi are NaN. The bounds hold only when the
%   moments come from a positive measure on [0, ZMAX]; C does not test this.
mom = mom(:);
n = numel(mom);
f = @(z) 1 ./ (1 - z);
if mod(n, 2) == 0
    [C.lo, C.nodes_lo, C.w_lo, r1] = qrule(mom, zmax, [], f);
    [C.hi, C.nodes_hi, C.w_hi, r2] = qrule(mom, zmax, [0; zmax], f);
else
    [C.lo, C.nodes_lo, C.w_lo, r1] = qrule(mom, zmax, 0, f);
    [C.hi, C.nodes_hi, C.w_hi, r2] = qrule(mom, zmax, zmax, f);
end
C.rcond = min(r1, r2);
C.singular = C.rcond < 1e-12;
if C.singular
    C.lo = NaN;
    C.hi = NaN;
    C.nodes_lo = NaN(size(C.nodes_lo));
    C.nodes_hi = NaN(size(C.nodes_hi));
    C.w_lo = NaN(size(C.w_lo));
    C.w_hi = NaN(size(C.w_hi));
end
if n >= 2
    C.aitken = mom(1) / (1 - mom(2) / mom(1));
else
    C.aitken = NaN;
end
end

function [val, nodes, wts, rc] = qrule(m, zmax, fixed, f)
n = numel(m);
P = numel(fixed);
k = (n - P) / 2;
if P == 0
    mm = m;
elseif P == 1 && fixed == 0
    mm = m(2:end);
elseif P == 1
    mm = zmax * m(1:end-1) - m(2:end);
else
    mm = zmax * m(2:end-1) - m(3:end);
end
rc = Inf;
if k > 0
    H = zeros(k, k);
    for i = 1:k
        for j = 1:k
            H(i, j) = mm(i + j - 1);
        end
    end
    rc = rcond(H);
    if ~(rc >= 1e-12)
        val = NaN;
        nodes = NaN(k + P, 1);
        wts = NaN(k + P, 1);
        return
    end
    cc = H \ (-mm(k+1:2*k));
    free = roots([1; flipud(cc)]);
    free = real(free);
else
    free = zeros(0, 1);
end
nodes = sort([free(:); fixed(:)]);
N = numel(nodes);
V = zeros(N, N);
for j = 1:N
    V(j, :) = nodes'.^(j - 1);
end
rc = min(rc, rcond(V));
if ~(rc >= 1e-12)
    val = NaN;
    wts = NaN(N, 1);
    return
end
wts = V \ m(1:N);
val = sum(wts .* f(nodes));
end
