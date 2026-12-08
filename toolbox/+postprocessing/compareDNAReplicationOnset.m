function out = compareDNAReplicationOnset(cycleTables, names, opts)
%COMPAREDNAREPLICATIONONSET  Control vs perturbation: DNA-replication ON switch vs nuclear size.
%
%   out = postprocessing.compareDNAReplicationOnset({Jctrl, Jpert}, ["control","CHIR124"])
%
% Compares, between two conditions of ONE experiment day, where DNA replication
% switches ON as a function of interphase nuclear geometry (the ON edge of
% plotDNAReplicationThreshold: onPhases cycles, response = DNA_FC >= fcThreshold),
% together with the context needed to read that shift (phase composition, DNA fold
% change per phase, nuclear-size distribution of the ON-phase cycles).
%
% Inputs
%   cycleTables : 1x2 cell of joined per-cycle tables (plotDNAReplicationRelations
%                 .cycleTable): DropletID CycleInDroplet NCvolRatio NucVol DNA Phase
%   names       : 1x2 string, condition names (reference condition FIRST)
%
% Both predictors are fit in log10 (N/C spans ~3 decades; plotDNAReplicationThreshold
% fits raw N/C, so its N/C switch value can differ slightly from .onset here).
%
% Options
%   fcThreshold (1.3)  replicating = DNA fold change >= this
%   onPhases    (1)    phases entering the ON-edge fit
%   phases      ([1 2 3]) phases shown in the composition / per-phase DNA tables
%   nBoot       (1000) DROPLET-cluster bootstrap resamples (cycles of one droplet
%                      are not independent, so droplets are resampled whole)
%   nBins       (8)    quantile bins for the empirical P(replicating | x) curve
%
% Output struct
%   .onset       Condition Predictor N nDroplets FracRep Threshold ThreshLo ThreshHi AUC Slope
%   .shift       Predictor Ratio RatioLo RatioHi BootP LRshiftP LRslopeP
%                (Ratio = threshold pert/ref; BootP = two-sided cluster-bootstrap p
%                 for Ratio==1; LR* = likelihood-ratio tests of a condition offset /
%                 condition x predictor slope term — cycle-level, anti-conservative)
%   .phaseComp   Condition Phase n Frac   (+ .phaseChi2P)
%   .dnaByPhase  Phase nRef nPert MedRef MedPert RankSumP
%   .nucVolOn    Condition n Median Q25 Q75   (+ .nucVolOnP rank-sum)
%   .curves      struct(cond,pred) -> binned x, frac, lo, hi and fitted b
%   .fcThreshold, .names, .predictors

arguments
    cycleTables (1,2) cell
    names (1,2) string
    opts.fcThreshold (1,1) double = 1.3
    opts.onPhases (1,:) double = 1
    opts.phases (1,:) double = [1 2 3]
    opts.nBoot (1,1) double = 1000
    opts.nBins (1,1) double = 8
end

preds = struct( ...
    "name",  {"nucVol", "ncRatio"}, ...
    "get",   {@(T) log10(T.NucVol), @(T) log10(T.NCvolRatio)}, ...
    "toNat", {@(v) 10.^v,           @(v) 10.^v});

out = struct("names", names, "fcThreshold", opts.fcThreshold, "predictors", string({preds.name}));

% ---- ON-edge subsets --------------------------------------------------------
E = cell(1,2);
for c = 1:2
    J = cycleTables{c};
    J = J(ismember(J.Phase, opts.onPhases) & isfinite(J.DNA) & J.NucVol > 0 & J.NCvolRatio > 0, :);
    J.Rep = double(J.DNA >= opts.fcThreshold);
    J.DropletID = string(J.DropletID);
    E{c} = J;
end

% ---- per-condition switch fit + droplet-cluster bootstrap --------------------
rows = {}; bootThr = cell(2, numel(preds));
curves = struct([]);
for p = 1:numel(preds)
    for c = 1:2
        J = E{c};
        x = preds(p).get(J); y = J.Rep;
        [thr, auc, b] = oneFit(x, y, preds(p).toNat);
        tb = clusterBoot(J, @(Jb) oneFit(preds(p).get(Jb), Jb.Rep, preds(p).toNat), opts.nBoot);
        bootThr{c,p} = tb;
        ci = prctile(tb, [2.5 97.5]);
        rows(end+1,:) = {names(c), string(preds(p).name), height(J), numel(unique(J.DropletID)), ...
            mean(y), thr, ci(1), ci(2), auc, b(2)}; %#ok<AGROW>
        curves(c,p).b = b;
        [curves(c,p).x, curves(c,p).frac, curves(c,p).lo, curves(c,p).hi, curves(c,p).n] = ...
            binnedFrac(x, y, opts.nBins, preds(p).toNat);
        curves(c,p).thr = thr; curves(c,p).ci = ci;
        curves(c,p).xRaw = preds(p).toNat(x); curves(c,p).yRaw = y;
    end
end
out.onset = cell2table(rows, "VariableNames", ...
    {'Condition','Predictor','N','nDroplets','FracRep','Threshold','ThreshLo','ThreshHi','AUC','Slope'});
out.curves = curves;

% ---- threshold shift: ratio (bootstrap) + likelihood-ratio tests ------------
srows = {};
for p = 1:numel(preds)
    r0 = out.onset.Threshold(out.onset.Predictor == preds(p).name);
    ratio = r0(2) / r0(1);
    rb = bootThr{2,p} ./ bootThr{1,p};
    rb = rb(isfinite(rb) & rb > 0);
    rci = prctile(rb, [2.5 97.5]);
    bootP = min(1, 2 * min(mean(rb <= 1), mean(rb >= 1)));
    % pooled logistic: Rep ~ x (+ cond) (+ x:cond)
    x = [preds(p).get(E{1}); preds(p).get(E{2})];
    y = [E{1}.Rep; E{2}.Rep];
    g = [zeros(height(E{1}),1); ones(height(E{2}),1)];
    T = table(x, g, y);
    ws = warning("off", "all"); cln = onCleanup(@() warning(ws));
    m0 = fitglm(T, "y ~ x",         "Distribution", "binomial");
    m1 = fitglm(T, "y ~ x + g",     "Distribution", "binomial");
    m2 = fitglm(T, "y ~ x + g + x:g", "Distribution", "binomial");
    lrShift = 1 - chi2cdf(2*(m1.LogLikelihood - m0.LogLikelihood), 1);
    lrSlope = 1 - chi2cdf(2*(m2.LogLikelihood - m1.LogLikelihood), 1);
    clear cln
    srows(end+1,:) = {string(preds(p).name), ratio, rci(1), rci(2), bootP, lrShift, lrSlope}; %#ok<AGROW>
end
out.shift = cell2table(srows, "VariableNames", ...
    {'Predictor','Ratio','RatioLo','RatioHi','BootP','LRshiftP','LRslopeP'});

% ---- phase composition -------------------------------------------------------
crows = {}; cnt = zeros(2, numel(opts.phases));
for c = 1:2
    J = cycleTables{c};
    for k = 1:numel(opts.phases)
        cnt(c,k) = nnz(J.Phase == opts.phases(k));
    end
    for k = 1:numel(opts.phases)
        crows(end+1,:) = {names(c), opts.phases(k), cnt(c,k), cnt(c,k)/sum(cnt(c,:))}; %#ok<AGROW>
    end
end
out.phaseComp = cell2table(crows, "VariableNames", {'Condition','Phase','n','Frac'});
out.phaseChi2P = chi2Contingency(cnt);

% ---- DNA fold change per phase ----------------------------------------------
drows = {};
for k = 1:numel(opts.phases)
    a = cycleTables{1}.DNA(cycleTables{1}.Phase == opts.phases(k));
    b = cycleTables{2}.DNA(cycleTables{2}.Phase == opts.phases(k));
    a = a(isfinite(a)); b = b(isfinite(b));
    p = NaN; if numel(a) >= 3 && numel(b) >= 3, p = ranksum(a, b); end
    drows(end+1,:) = {opts.phases(k), numel(a), numel(b), median(a), median(b), p}; %#ok<AGROW>
end
out.dnaByPhase = cell2table(drows, "VariableNames", {'Phase','nRef','nPert','MedRef','MedPert','RankSumP'});

% ---- nuclear volume of ON-phase cycles ---------------------------------------
vrows = {};
for c = 1:2
    v = E{c}.NucVol;
    vrows(end+1,:) = {names(c), numel(v), median(v), prctile(v,25), prctile(v,75)}; %#ok<AGROW>
end
out.nucVolOn = cell2table(vrows, "VariableNames", {'Condition','n','Median','Q25','Q75'});
out.nucVolOnP = ranksum(E{1}.NucVol, E{2}.NucVol);
out.onCycles = E;
end

% =====================================================================
function [thr, auc, b] = oneFit(x, y, toNat)
    thr = NaN; auc = NaN; b = [NaN; NaN];
    ok = isfinite(x) & isfinite(y); x = x(ok); y = y(ok);
    if numel(unique(y)) < 2 || numel(y) < 3, return; end
    ws = warning("off", "all"); cleanup = onCleanup(@() warning(ws));
    try
        b = glmfit(x, y, "binomial");
        if abs(b(2)) > 0, thr = toNat(-b(1)/b(2)); end
    catch
    end
    try
        [~,~,~,auc] = perfcurve(y, x, 1);
        if auc < 0.5, auc = 1 - auc; end
    catch
    end
end

function tb = clusterBoot(J, fitFn, nBoot)
% Resample droplets (with all their cycles) — cycles within a droplet share size
% history and extract state, so a cycle-level bootstrap would understate the CI.
    tb = nan(nBoot, 1);
    if nBoot < 20, return; end
    [ids, ~, gi] = unique(J.DropletID);
    rowsOf = accumarray(gi, (1:height(J))', [], @(r) {r});
    nD = numel(ids);
    for k = 1:nBoot
        pick = randi(nD, nD, 1);
        Jb = J(vertcat(rowsOf{pick}), :);
        if numel(unique(Jb.Rep)) < 2, continue; end
        tb(k) = fitFn(Jb);
    end
    tb = tb(isfinite(tb) & tb > 0);   % drop failed / degenerate (one-class) resamples
end

function [xc, frac, lo, hi, n] = binnedFrac(x, y, nBins, toNat)
% Equal-count bins of x; fraction replicating with a Wilson 95% interval.
    ok = isfinite(x) & isfinite(y); x = x(ok); y = y(ok);
    edges = unique(quantile(x, linspace(0, 1, nBins + 1)));
    nb = numel(edges) - 1;
    xc = nan(nb,1); frac = xc; lo = xc; hi = xc; n = xc;
    bin = discretize(x, edges);
    z = 1.96;
    for k = 1:nb
        m = bin == k;
        n(k) = nnz(m);
        if n(k) == 0, continue; end
        xc(k) = toNat(median(x(m)));
        ph = mean(y(m));
        frac(k) = ph;
        den = 1 + z^2/n(k);
        ctr = (ph + z^2/(2*n(k))) / den;
        hw  = z*sqrt(ph*(1-ph)/n(k) + z^2/(4*n(k)^2)) / den;
        lo(k) = ctr - hw; hi(k) = ctr + hw;
    end
end

function p = chi2Contingency(cnt)
    cnt = cnt(:, sum(cnt,1) > 0);
    E = sum(cnt,2) * sum(cnt,1) / sum(cnt(:));
    X2 = sum((cnt - E).^2 ./ E, "all");
    p = 1 - chi2cdf(X2, (size(cnt,1)-1) * (size(cnt,2)-1));
end
