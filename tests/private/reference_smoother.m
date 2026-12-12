function ref = reference_smoother(m, db_obs, range, multipliers, opts)
% REFERENCE_SMOOTHER  Smoothed initial state and shocks of a solved model, solved in one step.
%
% Syntax
%   ref = reference_smoother(m, db_obs, range, multipliers)
%   ref = reference_smoother(..., initial_mse=P0)
%   ref = reference_smoother(..., prior_factor="sqrt")
%
% Input
%   m            solved Model
%   db_obs       observations in levels (the same databank passed to kalmanFilter)
%   range        simulation range; the initial state is at range(1)-1
%   multipliers  standard-deviation multipliers in get(m, "eList") order (0 excludes a
%                shock): a vector (constant over time) or a matrix with one column per
%                period of range
%
% Options
%   initial_mse        covariance of xb(0); default: the unconditional covariance
%   prior_multipliers  SD multipliers used for the unconditional covariance only
%                      (default: multipliers); ones(...) gives the unmultiplied prior
%   prior_factor       "eig" (default): factor P0 by eigenvalues, dropping those below
%                      cutoff times the largest; "sqrt": build the factor of the
%                      unconditional covariance directly, by QR doubling, never forming P0
%   cutoff             relative eigenvalue cutoff for "eig" (default 1e-12)
%   keep_system        also return A and b (large; for diagnostics)
%
% Output
%   ref  struct: x0 (initial state xb, in the order of the last nb names of
%        get(m, "xVector")), shocks (ne-by-nper), fit (largest |A*u - b|),
%        singular_values of A, minus_loglik, initial_mse (as supplied or built),
%        initial_mse_effective (L0*L0', the prior actually used), and the dimensions.
%
% Description
%   The smoothed estimate is the mean of the initial state and the shocks given
%   the observations. With the first-order solution
%       xb(t) = Tb*xb(t-1) + Kb + Rb*e(t),   y(t) = Z*xb(t) + D + H*e(t),
%   prior xb(0) ~ N(xb_ss, P0) (P0 the unconditional covariance) and
%   e(t) ~ N(0, S^2), write the unknowns in standard-deviation units u, so that
%   xb(0) = xb_ss + L0*u0 and e(t) = S*u(t). Every observed y is then a linear
%   function of u: A*u = b. The conditional mean is the smallest u that meets
%   the observations exactly, u = A'*inv(A*A')*b, computed through the QR
%   factorization of A' (no inverse is formed). It is the same estimate as a
%   Kalman (RTS) smoother, without the recursion.

arguments
    m (1, 1) {mustBeA(m, "Model")}
    db_obs (1, 1) struct
    range {mustBeVector, mustBeNumeric}
    multipliers {mustBeNumeric, mustBeNonnegative}
    opts.initial_mse double = []
    opts.prior_multipliers double = []
    opts.prior_factor (1, 1) string {mustBeMember(opts.prior_factor, ["eig", "sqrt"])} = "eig"
    opts.cutoff (1, 1) double {mustBeNonnegative} = 1e-12
    opts.keep_system (1, 1) logical = false
end

[T, R, K, Z, H, D, ~, Omg] = sspace(m, Triangular=false);
nb = size(T, 2);
nf = size(T, 1) - nb;
Tb = T(nf+1:end, :);  Rb = R(nf+1:end, 1:size(H, 2));  Kb = K(nf+1:end);
xVector = reshape(string(get(m, "xVector")), [], 1);
yNames = reshape(string(get(m, "yVector")), [], 1);
shockNames = reshape(string(get(m, "eList")), [], 1);
stdValues = access(m, "std-values");
if isvector(multipliers), multipliers = repmat(multipliers(:), 1, numel(range)); end
S = arrayfun(@(n) stdValues.("std_" + n), shockNames) .* multipliers;   % ne-by-nper
active = any(S > 0, 2);   % shocks active in some period; zero SD elsewhere gives a zero column
sd = sqrt(diag(Omg));  Cr = Omg ./ (sd*sd');  Cr(sd == 0, :) = 0;  Cr(:, sd == 0) = 0;   % correlations
Cr(1:numel(sd)+1:end) = 1;
factorOf = @(s) i_cov_factor(Cr, s);   % F with F*F' = Cr .* (s*s'); diag(s) without correlations

% Steady state of xb, in logs for !log variables
ss = get(m, "steadyLevel");  isLog = get(m, "isLog");
xbNames = xVector(nf+1:end);
xbSS = zeros(nb, 1);
for i = 1:nb
    [name, lag] = i_parse(xbNames(i), ss);
    xbSS(i) = ss.(name);
    if isLog.(name), xbSS(i) = log(xbSS(i)); end
end

% Prior of xb(0): factor L0 with L0*L0' the covariance
Sp = S(:, 1);
if ~isempty(opts.prior_multipliers)
    Sp = arrayfun(@(n) stdValues.("std_" + n), shockNames) .* opts.prior_multipliers(:);
end
Lq = Rb * factorOf(Sp);   % Q = Lq*Lq'
if isempty(opts.initial_mse)
    rho = max(abs(eig(Tb)));
    assert(rho < 1, "reference_smoother:NotStationary", ...
        "The unconditional prior needs a stable Tb; largest root %.6f.", rho);
end
if isempty(opts.initial_mse) && opts.prior_factor == "sqrt"
    % P0 = sum_k Tb^k Q Tb^k'; doubling on the factor: L <- qr([L, Tk*L]')'
    L0 = Lq;  Tk = Tb;
    for k = 1:60
        [~, Rq] = qr([L0, Tk*L0]', "econ");
        L0 = Rq';  Tk = Tk*Tk;
        if norm(Tk, 1) < eps, break, end
    end
    assert(norm(Tk, 1) < eps, "reference_smoother:NoConvergence", "Doubling did not converge.");
    P0 = L0*L0';
else
    if isempty(opts.initial_mse)
        P0 = Lq*Lq';  Tk = Tb;
        for k = 1:60
            P0 = P0 + Tk*P0*Tk';  Tk = Tk*Tk;
            if norm(Tk, 1) < eps, break, end
        end
        assert(norm(Tk, 1) < eps, "reference_smoother:NoConvergence", "Doubling did not converge.");
    else
        P0 = opts.initial_mse;
    end
    P0 = (P0 + P0')/2;
    [V, lambda] = eig(P0, "vector");
    lambda(lambda < opts.cutoff*max(lambda)) = 0;   % roundoff-level directions have zero variance
    L0 = V .* sqrt(lambda)';
end

% Observations: date index, row of y, deviation from the zero-shock path
Y = nan(numel(yNames), numel(range));
for i = 1:numel(yNames)
    Y(i, :) = double(db_obs.(yNames(i))(range));
end
nper = find(any(isfinite(Y), 1), 1, "last");
xPrior = xbSS;  b = [];  rows = zeros(0, 2);
for t = 1:nper
    xPrior = Tb*xPrior + Kb;
    observed = find(isfinite(Y(:, t)));
    b = [b; Y(observed, t) - Z(observed, :)*xPrior - D(observed)]; %#ok<AGROW>
    rows = [rows; [repmat(t, numel(observed), 1), observed]]; %#ok<AGROW>
end

% A: response of every observation to u0 and to each period's active shocks
na = nnz(active);
A = zeros(size(b, 1), nb + nper*na);
F = arrayfun(@(s) i_cov_factor(Cr(active, active), S(active, s)), 1:nper, UniformOutput=false);   % e(s) = F{s}*u(s)
Phi = eye(nb);  Psi = cell(nper, 1);  Psi{1} = Rb(:, active);   % Psi{k} = Tb^(k-1)*Rb
for k = 2:nper, Psi{k} = Tb*Psi{k-1}; end
for t = 1:nper
    Phi = Tb*Phi;
    r = rows(:, 1) == t;  obs = rows(r, 2);
    A(r, 1:nb) = Z(obs, :) * Phi * L0;
    for s = 1:t
        block = Z(obs, :) * Psi{t-s+1};
        if s == t, block = block + H(obs, active); end
        A(r, nb + (s-1)*na + (1:na)) = block * F{s};
    end
end

% Minimum-norm solution through QR of A'
[Qa, Ra_] = qr(A', "econ");
w = Ra_' \ b;
u = Qa * w;

ref = struct();
ref.x0 = xbSS + L0*u(1:nb);
ref.shocks = zeros(numel(shockNames), numel(range));
us = reshape(u(nb+1:end), na, nper);
for s = 1:nper, ref.shocks(active, s) = F{s} * us(:, s); end
ref.fit = max(abs(A*u - b));
ref.singular_values = svd(Ra_);
ref.minus_loglik = 0.5*(numel(b)*log(2*pi) + 2*sum(log(abs(diag(Ra_)))) + sum(w.^2));
ref.observation_count = numel(b);
ref.unknown_count = numel(u);
ref.last_observed = range(nper);
ref.xb_names = xbNames;
ref.xb_ss = xbSS;
ref.initial_mse = P0;
ref.initial_mse_effective = L0*L0';
ref.initial_factor = L0;
ref.u = u;
if opts.keep_system
    ref.A = A;  ref.b = b;
end
ref.shock_names = shockNames;
end

function [name, lag] = i_parse(entry, ss)
% Variable name and lag of a state-vector entry such as "C_a{-1}" or "log_K_1_a".
name = extractBefore(entry + "{", "{");
lag = 0;
if contains(entry, "{"), lag = str2double(extractBetween(entry, "{", "}")); end
if ~isfield(ss, name) && startsWith(name, "log_"), name = extractAfter(name, 4); end
end

function F = i_cov_factor(Cr, s)
% Factor of the covariance Cr .* (s*s'): lower Cholesky on the shocks with s > 0, zero elsewhere
s = s(:);  on = s > 0;
F = zeros(numel(s));
F(on, on) = chol(Cr(on, on) .* (s(on)*s(on)'), "lower");
end
