function B = sw_bayes(sw, v0, l, Tt, m, snr, opts)
%SW_BAYES  Bayesian-D criterion of a bang-bang path for one exponential branch.
%   B = SW_BAYES(SW, V0, L, TT, M, SNR, OPTS) evaluates, for the kernel
%   k(t) = (g/tau) exp(-t/tau) with theta = (log g, log tau) and a Gaussian
%   prior theta ~ N(theta0, Gamma), Gamma = diag(OPTS.sd.^2) (default sd 1 for
%   both), the expected-utility criterion
%       PHI = E_prior log det(Gamma^-1 + F(theta)),
%   with F the exact finite-T Fisher information (SW_BRANCH_FISHER, unknown
%   polynomial background of degree M profiled out) of the path given by SW,
%   V0, L. Time is measured in units of the prior median tau0, so TT = T/tau0;
%   the dimensionless signal-to-noise ratio is
%       SNR = g0 U sqrt(tau0) / sigma = (g0 U / sigma_s) sqrt(tau0 / dt)
%   for readings every dt with noise sd sigma_s (SNR may be a vector). Then
%   F(theta) = SNR^2 exp(2 z_g) F_1(tau0 exp(z_tau)), and the expectation is
%   a tensor Gauss-Hermite rule with OPTS.ngh nodes per parameter (default 5;
%   log1p keeps the full relative accuracy of PHI at small SNR).
%   B.phi is PHI (one value per SNR), B.eig = (PHI + log det Gamma)/2 is the
%   Laplace approximation of the expected information gain in nats, and
%   B.lam the eigenvalues of Gamma^(1/2) F(theta0) Gamma^(1/2) (columns per SNR).
if nargin < 7
    opts = struct();
end
sd = [1, 1];
ngh = 5;
if isfield(opts, 'sd'), sd = opts.sd; end
if isfield(opts, 'ngh'), ngh = opts.ngh; end
[z, wz] = sw_gauss_hermite(ngh);
snr = snr(:)';
D = diag(sd);
lam = zeros(2, ngh);
for b = 1:ngh
    taub = exp(sd(2) * z(b));
    Fb = sw_branch_fisher(1, taub, Tt, sw, v0, l, m);
    lam(:, b) = sort(eig(D * Fb * D));
end
lam = max(lam, 0);
phi = zeros(1, numel(snr));
for a = 1:ngh
    sc = exp(2 * sd(1) * z(a)) * snr.^2;
    for b = 1:ngh
        phi = phi + wz(a) * wz(b) * (log1p(sc * lam(1, b)) + log1p(sc * lam(2, b)));
    end
end
ldG = 2 * sum(log(sd));
B = struct();
B.phi = phi - ldG;
B.eig = phi / 2;
F0 = sw_branch_fisher(1, 1, Tt, sw, v0, l, m);
l0 = sort(eig(D * F0 * D));
B.lam = l0 * snr.^2;
end
