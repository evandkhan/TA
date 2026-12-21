
function [M,info] = qw_partial_moment(r,v,q,beta,eta,N)
% QW_PARTIAL_MOMENT
% Upper partial moment:
% M_r(v) = integral_v^infinity x^r f(x) dx
%
% Closed form:
% Incomplete beta for q~=1
% Upper incomplete gamma for q=1
%
% Numerical verification:
% Composite Simpson 1/3 and trapezoidal rules.
%
% Numerical integration uses the survival-quantile
% transformation u = S(v)*s^m, 0 <= s <= 1.

if nargin < 6 || isempty(N)
    N = 16384;
end

%% 1. INPUT VALIDATION

if ~isscalar(r) || ~ismember(r,[0 1 2])
    error('r harus bernilai 0, 1, atau 2.');
end

if ~isscalar(v) || ~isfinite(v) || v < 0
    error('v harus nonnegatif dan finite.');
end

if any(~isfinite([q,beta,eta])) || ...
        q >= 2 || beta <= 0 || eta <= 0
    error('Parameter q-Weibull tidak valid.');
end

if ~isscalar(N) || N < 2 || ...
        N ~= floor(N) || mod(N,2) ~= 0
    error('N harus bilangan bulat positif genap.');
end

info = struct();

info.Order = r;
info.Threshold = v;
info.N = N;

%% 2. CHECK MOMENT EXISTENCE

tau = Inf;

if q > 1
    tau = beta*(2-q)/(q-1);
end

info.TailIndex = tau;

if q > 1 && tau <= r

    M = Inf;

    info.MomentExists = false;
    info.Simpson = Inf;
    info.Trapezoid = Inf;

    return;

end

info.MomentExists = true;

%% 3. CHECK FINITE SUPPORT FOR q < 1

if q < 1

    ymax = eta*(1/(1-q))^(1/beta);

    if v >= ymax

        M = 0;

        info.SurvivalAtThreshold = 0;
        info.Simpson = 0;
        info.Trapezoid = 0;
        info.AbsErrorSimpson = 0;
        info.AbsErrorTrapezoid = 0;
        info.RelErrorSimpson = 0;
        info.RelErrorTrapezoid = 0;

        return;

    end

end

%% 4. CLOSED-FORM MOMENT

M = local_closed_form(r,v,q,beta,eta);

%% 5. SURVIVAL PROBABILITY

S0 = exp(qw_logsurv(v,q,beta,eta));

if S0 <= 0
    error(['Survival mengalami underflow. ', ...
           'Pemeriksaan kuadratur perlu penanganan khusus.']);
end

info.SurvivalAtThreshold = S0;

%% 6. POWER TRANSFORMATION

if q > 1

    m = ceil(6/(1-r/tau));

elseif q == 1

    m = 8;

else

    c = (2-q)/(1-q);

    m = max(6,ceil(6*c));

end

info.TransformPower = m;

%% 7. INDEPENDENT NUMERICAL INTEGRATION

[Ms,Mt] = local_quadrature( ...
    r,q,beta,eta,S0,m,N);

info.Simpson = Ms;
info.Trapezoid = Mt;

%% 8. NUMERICAL ERRORS

info.AbsErrorSimpson = abs(Ms-M);

info.AbsErrorTrapezoid = abs(Mt-M);

denom = max(abs(M),realmin);

info.RelErrorSimpson = ...
    info.AbsErrorSimpson/denom;

info.RelErrorTrapezoid = ...
    info.AbsErrorTrapezoid/denom;

end


%% ==========================================
% LOCAL FUNCTION: CLOSED-FORM MOMENT
% ===========================================

function M = local_closed_form(r,v,q,beta,eta)

a = r/beta;

if q > 1

    k = (2-q)/(q-1);

    if k <= a

        M = Inf;
        return;

    end

    if v == 0

        z = 1;

    else

        logU = log(q-1) + ...
            beta*(log(v)-log(eta));

        logDen = max(logU,0) + ...
            log1p(exp(-abs(logU)));

        z = exp(-logDen);

    end

    I = betainc(z,k-a,a+1);

    if I == 0

        M = 0;

    else

        logM = r*log(eta) ...
            - a*log(q-1) ...
            + log(k) ...
            + betaln(k-a,a+1) ...
            + log(I);

        M = exp(logM);

    end

elseif q == 1

    s = 1+r/beta;

    if v == 0

        z = 0;

    else

        logz = beta*(log(v)-log(eta));

        if logz > log(realmax)
            z = Inf;
        else
            z = exp(logz);
        end

    end

    I = gammainc(z,s,'upper');

    if I == 0

        M = 0;

    else

        logM = r*log(eta) ...
            + gammaln(s) ...
            + log(I);

        M = exp(logM);

    end

else

    c = (2-q)/(1-q);

    if v == 0

        w = 1;

    else

        logU = log(1-q) + ...
            beta*(log(v)-log(eta));

        if logU >= 0

            M = 0;
            return;

        end

        w = -expm1(logU);

    end

    I = betainc(w,c,a+1);

    if I == 0

        M = 0;

    else

        logM = r*log(eta) ...
            - a*log(1-q) ...
            + log(c) ...
            + betaln(a+1,c) ...
            + log(I);

        M = exp(logM);

    end

end

end


%% ==========================================
% LOCAL FUNCTION: SIMPSON AND TRAPEZOID
% ===========================================

function [Ms,Mt] = local_quadrature( ...
    r,q,beta,eta,S0,m,N)

s = (0:N)'/N;

g = zeros(size(s));

idx = s > 0;

logs = log(s(idx));

logu = log(S0) + m*logs;

logdu = log(S0) + log(m) ...
    + (m-1)*logs;

if q > 1

    k = (2-q)/(q-1);

    logw = -logu/k;

    logDiff = logw + log(-expm1(-logw));

    logy = log(eta) + ...
        (logDiff-log(q-1))/beta;

elseif q == 1

    z = -logu;

    logy = log(eta) + log(z)/beta;

else

    c = (2-q)/(1-q);

    logw = logu/c;

    logOneMinus = log(-expm1(logw));

    logy = log(eta) + ...
        (logOneMinus-log(1-q))/beta;

end

if r == 0

    logyr = zeros(size(logy));

else

    logyr = r*logy;

end

logg = logyr + logdu;

g(idx) = exp(logg);

if any(isnan(g)) || any(isinf(g))

    error('Integrand numerik tidak finite.');

end

h = 1/N;

%% Composite trapezoidal rule

Mt = h*( ...
    0.5*g(1) + ...
    sum(g(2:end-1)) + ...
    0.5*g(end));

%% Composite Simpson 1/3 rule

Ms = h/3*( ...
    g(1) + ...
    g(end) + ...
    4*sum(g(2:2:N)) + ...
    2*sum(g(3:2:N-1)));

end
