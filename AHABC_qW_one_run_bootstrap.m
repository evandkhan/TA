function out = AHABC_qW_one_run_bootstrap(y, seed, opts)
%AHABC_QW_ONE_RUN One independent AHABC run for q-Weibull MLE.
% Coordinates are z = [q, log(beta), log(eta)].
% ABC has employed, onlooker and scout phases. After a scout event,
% Nelder-Mead receives NS = C * limit * cumulativeScoutCount evaluations
% in the current cycle, capped by the remaining global FE budget.
%
% Important implementation safeguards:
%   1) The best point found over the ENTIRE run is stored separately.
%   2) bestTol is used only to define meaningful progress/stagnation.
%   3) Every objective evaluation is counted in NFE.
%   4) Nelder-Mead uses rhoNM > 0 with the conventional contraction formula.

if nargin < 3
    error('Usage: out = AHABC_qW_one_run_bootstrap(y, seed, opts).');
end

y = double(y(:));
if isempty(y) || any(~isfinite(y)) || any(y <= 0)
    error('All observations must be finite and strictly positive.');
end

rng(seed, 'twister');

% Defaults.
if ~isfield(opts,'FoodNumber'), opts.FoodNumber = 50; end
if ~isfield(opts,'limit'), opts.limit = 150; end
if ~isfield(opts,'C'), opts.C = 1; end
if ~isfield(opts,'maxFE'), opts.maxFE = 200000; end
if ~isfield(opts,'maxBestTrial'), opts.maxBestTrial = 1000; end
if ~isfield(opts,'maxCycle'), opts.maxCycle = 50000; end
if ~isfield(opts,'qBounds'), opts.qBounds = [-10, 1.999]; end
if ~isfield(opts,'betaBounds'), opts.betaBounds = [0.1, 60]; end
if ~isfield(opts,'etaBounds')
    opts.etaBounds = [max(min(y)*1e-3,1e-8), 10*max(y)];
end
if ~isfield(opts,'alphaNM'), opts.alphaNM = 1; end
if ~isfield(opts,'gammaNM'), opts.gammaNM = 2; end
if ~isfield(opts,'rhoNM'), opts.rhoNM = 0.5; end
if ~isfield(opts,'deltaNM'), opts.deltaNM = 0.5; end
if ~isfield(opts,'bestTol'), opts.bestTol = 1e-14; end
if ~isfield(opts,'maxInitAttempts'), opts.maxInitAttempts = 500000; end

SN = opts.FoodNumber;
D = 3;
if ~isscalar(SN) || SN < D+1 || SN ~= floor(SN)
    error('FoodNumber must be an integer >= 4.');
end
if ~isscalar(opts.maxFE) || opts.maxFE < SN || opts.maxFE ~= floor(opts.maxFE)
    error('maxFE must be an integer >= FoodNumber.');
end
if ~isscalar(opts.limit) || opts.limit < 1 || opts.limit ~= floor(opts.limit)
    error('limit must be a positive integer number of unsuccessful trials.');
end
if ~isscalar(opts.maxBestTrial) || opts.maxBestTrial < 1 || ...
        opts.maxBestTrial ~= floor(opts.maxBestTrial)
    error('maxBestTrial must be a positive integer.');
end
if ~isscalar(opts.maxCycle) || opts.maxCycle < 1 || opts.maxCycle ~= floor(opts.maxCycle)
    error('maxCycle must be a positive integer.');
end
if ~isscalar(opts.C) || ~isfinite(opts.C) || opts.C <= 0
    error('C must be finite and positive.');
end
if ~isscalar(opts.bestTol) || ~isfinite(opts.bestTol) || opts.bestTol < 0
    error('bestTol must be finite and nonnegative.');
end
if ~(opts.alphaNM > 0 && opts.gammaNM > 1 && ...
        opts.rhoNM > 0 && opts.rhoNM < 1 && ...
        opts.deltaNM > 0 && opts.deltaNM < 1)
    error('Nelder-Mead coefficients are outside their conventional ranges.');
end

qLB = opts.qBounds(1); qUB = opts.qBounds(2);
bLB = opts.betaBounds(1); bUB = opts.betaBounds(2);
eLB = opts.etaBounds(1); eUB = opts.etaBounds(2);
if ~(qLB < qUB && qUB < 2 && bLB > 0 && bLB < bUB && ...
        eLB > 0 && eLB < eUB)
    error('Invalid parameter search bounds.');
end

% Work in q and log-positive parameters.
lb = [qLB, log(bLB), log(eLB)];
ub = [qUB, log(bUB), log(eUB)];

nfe = 0;
nfeNM = 0;
totalScouts = 0;
trial = zeros(SN,1);
pop = zeros(SN,D);
fit = inf(SN,1);

% Feasible initial population.
for i = 1:SN
    pop(i,:) = randomFeasible();
    fit(i) = evaluate(pop(i,:));
end

[bestNLL, ib] = min(fit);
if ~isfinite(bestNLL) || bestNLL >= 1e99
    error('No finite feasible initial candidate was found.');
end
bestZ = pop(ib,:);

% Trace columns:
% NFE, global-best NLL, q, beta, eta, cumulative scouts, cycle,
% requested NS this cycle, cumulative NM FE, NM FE this cycle,
% best NLL in the current population.
trace = [nfe, bestNLL, bestZ(1), exp(bestZ(2)), exp(bestZ(3)), ...
    totalScouts, 0, 0, 0, 0, min(fit)];

stallCycles = 0;
cycle = 0;
status = 'maxFE';

while nfe < opts.maxFE && cycle < opts.maxCycle
    cycle = cycle + 1;

    % -------------------- Employed-bee phase --------------------
    for i = 1:SN
        if nfe >= opts.maxFE, break; end
        k = randi(SN-1);
        if k >= i, k = k + 1; end
        j = randi(D);
        phi = 2*rand - 1;
        candidate = pop(i,:);
        candidate(j) = pop(i,j) + phi*(pop(i,j)-pop(k,j));
        fCandidate = evaluate(candidate);
        if fCandidate < fit(i)
            pop(i,:) = candidate;
            fit(i) = fCandidate;
            trial(i) = 0;
        else
            trial(i) = trial(i) + 1;
        end
    end

    % -------------------- Onlooker-bee phase --------------------
    if nfe < opts.maxFE
        fitness = zeros(SN,1);
        nonnegative = (fit >= 0);
        fitness(nonnegative) = 1 ./ (1 + fit(nonnegative));
        fitness(~nonnegative) = 1 + abs(fit(~nonnegative));
        if ~all(isfinite(fitness)) || sum(fitness) <= 0
            probability = ones(SN,1)/SN;
        else
            probability = fitness ./ sum(fitness);
        end
        cumulativeProbability = cumsum(probability);

        for m = 1:SN
            if nfe >= opts.maxFE, break; end
            u = rand;
            i = find(u <= cumulativeProbability,1,'first');
            if isempty(i), i = SN; end
            k = randi(SN-1);
            if k >= i, k = k + 1; end
            j = randi(D);
            phi = 2*rand - 1;
            candidate = pop(i,:);
            candidate(j) = pop(i,j) + phi*(pop(i,j)-pop(k,j));
            fCandidate = evaluate(candidate);
            if fCandidate < fit(i)
                pop(i,:) = candidate;
                fit(i) = fCandidate;
                trial(i) = 0;
            else
                trial(i) = trial(i) + 1;
            end
        end
    end

    % -------------------- Scout-bee phase --------------------
    for i = 1:SN
        if nfe >= opts.maxFE, break; end
        if trial(i) >= opts.limit
            newSource = randomFeasible();
            newFitness = evaluate(newSource);
            pop(i,:) = newSource;
            fit(i) = newFitness;
            trial(i) = 0;
            totalScouts = totalScouts + 1;
        end
    end

    % -------------------- Adaptive Nelder-Mead phase --------------------
    NSrequested = 0;
    NMcycleFE = 0;
    if totalScouts > 0 && nfe < opts.maxFE
        [~, order] = sort(fit,'ascend');
        oldTopFit = fit(order(1:D+1));
        simplex = pop(order(1:D+1),:);
        simplexFit = oldTopFit;

        % Bab 2 defines N_scout as the cumulative number of scout bees.
        % NS is the per-invocation evaluation budget at the current cycle.
        NSrequested = floor(opts.C * opts.limit * totalScouts);
        NSbudget = min(NSrequested, opts.maxFE - nfe);
        localStartNFE = nfe;
        [simplex, simplexFit] = nmLocalSearch(simplex, simplexFit, NSbudget);
        NMcycleFE = nfe - localStartNFE;
        nfeNM = nfeNM + NMcycleFE;

        [simplexFit, sOrder] = sort(simplexFit,'ascend');
        simplex = simplex(sOrder,:);
        [~, order] = sort(fit,'ascend');

        % Greedy insertion: local search must not worsen the corresponding
        % top population ranks. Reset trial only for ranks actually improved.
        for j = 1:D+1
            idx = order(j);
            if simplexFit(j) < fit(idx)
                pop(idx,:) = simplex(j,:);
                fit(idx) = simplexFit(j);
                trial(idx) = 0;
            end
        end
    end

    % Update the global best strictly, even for improvements smaller than
    % the stagnation tolerance. The tolerance only controls stall counting.
    [currentBest, ib] = min(fit);
    previousGlobalBest = bestNLL;
    if currentBest < bestNLL
        bestNLL = currentBest;
        bestZ = pop(ib,:);
    end

    meaningfulThreshold = opts.bestTol * (1 + abs(previousGlobalBest));
    if (previousGlobalBest - currentBest) > meaningfulThreshold
        stallCycles = 0;
    else
        stallCycles = stallCycles + 1;
    end

    trace(end+1,:) = [nfe, bestNLL, bestZ(1), exp(bestZ(2)), ...
        exp(bestZ(3)), totalScouts, cycle, NSrequested, nfeNM, ...
        NMcycleFE, currentBest]; %#ok<AGROW>

    if stallCycles >= opts.maxBestTrial
        status = 'maxBestTrial';
        break;
    end
end

if nfe >= opts.maxFE
    status = 'maxFE';
elseif cycle >= opts.maxCycle && strcmp(status,'maxFE')
    status = 'maxCycle';
end

% IMPORTANT: return the best point found over the whole run, not min(fit).
out = struct();
out.q = bestZ(1);
out.beta = exp(bestZ(2));
out.eta_juta = exp(bestZ(3));
out.NLL = bestNLL;
out.NFE = nfe;
out.NFE_NM = nfeNM;
out.NFE_ABC = nfe - nfeNM;
out.Nscout = totalScouts;
out.cycles = cycle;
out.stallCycles = stallCycles;
out.status = status;
out.seed = seed;
out.trace = trace;
out.populationBestNLL = min(fit);
out.bestCoordinates = bestZ;
out.NS_last_requested = NSrequested;
out.searchBounds = struct('q',opts.qBounds,'beta',opts.betaBounds, ...
    'eta',opts.etaBounds,'coordinate','[q, log(beta), log(eta)]');

    % ==================== Nested helper functions ====================
    function f = evaluate(z)
        if nfe >= opts.maxFE
            f = 1e100;
            return;
        end
        nfe = nfe + 1;
        if ~isFeasible(z)
            f = 1e100;
            return;
        end
        theta = [z(1), exp(z(2)), exp(z(3))];
        f = qw_nll_bootstrap(y,theta);
        if ~isfinite(f), f = 1e100; end
    end

    function ok = isFeasible(z)
        ok = false;
        if numel(z) ~= D || any(~isfinite(z)) || any(z < lb) || any(z > ub)
            return;
        end
        q = z(1);
        beta = exp(z(2));
        eta = exp(z(3));
        if ~(q < 2 && beta > 0 && eta > 0)
            return;
        end
        if q < 1
            logA = log1p(-q) + beta.*(log(y)-log(eta));
            if any(logA >= 0)
                return;
            end
        end
        ok = true;
    end

    function z = randomFeasible()
        for attempt = 1:opts.maxInitAttempts
            zTry = lb + rand(1,D).*(ub-lb);
            if isFeasible(zTry)
                z = zTry;
                return;
            end
        end
        % Fallback in the unbounded-support region q > 1.
        qFallbackLB = max(qLB,1+1e-8);
        if qFallbackLB >= qUB
            error('Could not draw a feasible point; review q bounds and eta bounds.');
        end
        qFallback = qFallbackLB + rand*(qUB-qFallbackLB);
        z = [qFallback, ...
             log(bLB + rand*(bUB-bLB)), ...
             log(eLB + rand*(eUB-eLB))];
        if ~isFeasible(z)
            error('Failed to generate a feasible initial candidate.');
        end
    end

    function [S, SF] = nmLocalSearch(S, SF, budget)
        localStart = nfe;
        while (nfe-localStart) < budget && nfe < opts.maxFE
            [SF, idx] = sort(SF,'ascend');
            S = S(idx,:);
            centroid = mean(S(1:D,:),1);
            worst = S(end,:);
            fWorst = SF(end);

            % Reflection.
            xr = centroid + opts.alphaNM*(centroid-worst);
            if ~hasLocalBudget(), break; end
            fr = evaluate(xr);

            if fr < SF(1)
                % Expansion.
                if hasLocalBudget()
                    xe = centroid + opts.gammaNM*(xr-centroid);
                    fe = evaluate(xe);
                    if fe < fr
                        S(end,:) = xe; SF(end) = fe;
                    else
                        S(end,:) = xr; SF(end) = fr;
                    end
                else
                    S(end,:) = xr; SF(end) = fr;
                end
            elseif fr < SF(D)
                S(end,:) = xr;
                SF(end) = fr;
            else
                if fr < fWorst
                    % Outside contraction: centroid + rho*(reflection-centroid).
                    xc = centroid + opts.rhoNM*(xr-centroid);
                    if ~hasLocalBudget(), break; end
                    fc = evaluate(xc);
                    if fc <= fr
                        S(end,:) = xc; SF(end) = fc;
                    else
                        [S,SF] = shrinkSimplex(S,SF);
                    end
                else
                    % Inside contraction: centroid + rho*(worst-centroid).
                    xc = centroid + opts.rhoNM*(worst-centroid);
                    if ~hasLocalBudget(), break; end
                    fc = evaluate(xc);
                    if fc < fWorst
                        S(end,:) = xc; SF(end) = fc;
                    else
                        [S,SF] = shrinkSimplex(S,SF);
                    end
                end
            end
        end

        function tf = hasLocalBudget()
            tf = ((nfe-localStart) < budget) && (nfe < opts.maxFE);
        end

        function [S2,SF2] = shrinkSimplex(S1,SF1)
            [SF1,idx1] = sort(SF1,'ascend');
            S1 = S1(idx1,:);
            S2 = S1;
            SF2 = SF1;
            for kk = 2:D+1
                if ~hasLocalBudget(), break; end
                S2(kk,:) = S1(1,:) + opts.deltaNM*(S1(kk,:)-S1(1,:));
                SF2(kk) = evaluate(S2(kk,:));
            end
        end
    end
end
