function out = analyzeNuclearGrowth(nucTs, nucDataSets, condNames, opts)
%ANALYZENUCLEARGROWTH  WHY does the Chk1 inhibitor lower the N/C trajectory?
%
% Follow-up to postprocessing.decomposeChk1NuclearPeriod, where most of the
% control-vs-inhibitor period gap was "B2": at the same time, control nuclei sit
% at a higher cycle-start N/C on a shared N/C -> period curve. Three candidate
% mechanisms for the lower inhibitor N/C trajectory:
%   (1) GROWTH RATE — Chk1 directly affects how fast the nucleus grows in interphase
%   (2) MITOTIC RESET — the N/C lost/gained across mitosis differs (DNA content /
%       nuclear re-formation; Chk1 inhibition can compromise replication)
%   (3) TIMING (feedback) — shorter cycles give less time to grow and more resets
%       per unit time, with the same growth law
%
% PER-CYCLE ACCOUNTING (log10 N/C; windows from extractShapeFeatures):
%   growth G = log NCend(n) - log NC0(n)        over GrowthDtMin (dt)
%   reset  R = log NC0(n+1) - log NCend(n)      across mitosis (same droplet)
%   so the start-N/C change per cycle is exactly G + R, over the period P.
% Per start-time bin and condition (sums over complete cycles):
%   r   = sum G / sum dt      time-weighted interphase growth rate   [mechanism 1]
%   Rb  = mean R              reset per mitosis                       [mechanism 2]
%   f   = sum dt / sum P      fraction of time spent growing          [mechanism 3]
%   nu  = N / sum P           mitoses per minute                      [mechanism 3]
%   s   = r*f + Rb*nu         = sum(G+R)/sum P, the per-time N/C slope (exact)
% The control-minus-inhibitor slope difference ds is split EXACTLY into rate /
% reset / timing parts by a 3-factor Shapley decomposition (average marginal effect
% of switching each factor from inhibitor to control value, over all orderings).
% Bins are weighted by control cycle counts (as in the period decomposition).
%
% MATCHED CONDITION EFFECTS (control - inhibitor, droplet-cluster bootstrap), with
% the SAME matching as decomposeChk1NuclearPeriod's "direct" term: LOWESS curves
% y = f_arm(x) per condition, the gap mean_inh[f_ctrl(x) - f_inh(x)] taken within
% start-time bins and averaged with control-count weights. (A parametric regression
% with logNC + logNC^2 + linear time was tried first and badly misfit the steep,
% near-exponential N/C dependence of interphase length, producing a spurious
% +15 min "direct" interphase effect.)
%   growth rate G/dt    vs x = log start N/C
%   interphase duration vs x = log start N/C
%   reset R             vs x = log end N/C
%   DNA fold change     vs x = log start N/C   (if DNA_FC_CYCLE present)
%
% Reading the answer:
%   timing dominates ds, rate & reset effects ~0   -> feedback (cycle speed)
%   rate part large, growth-rate effect < 0 for inh -> Chk1 acts on nuclear growth
%   reset part large (with lower DNA fold change)   -> replication / DNA content
%
% INPUTS
%   nucTs       : 1x2 cell of extractShapeFeatures tables (Nuc+) with StartNCvolRatio,
%                 EndNCvolRatio, GrowthDtMin, InterphaseDurMin, DropletID, CycleInDroplet,
%                 Position, Droplet, IsValidCycle.
%   nucDataSets : 1x2 cell of Nuc(+) dataSet structs (.cycle START/END_FRAME;
%                 DNA_FC_CYCLE optional — from calcCycleAdditionalFeatures).
%   condNames   : 1x2 string, e.g. ["control","inhibitor"].
%   opts (name-value)
%     .controlName : default condNames(1)
%     .nBoot       : droplet-cluster bootstrap resamples. default 1000
%     .binEdges    : start-time bin edges (e.g. decomposeChk1NuclearPeriod .info.binEdges);
%                    default [] -> quantiles of control start times (opts.nTimeBins)
%     .nTimeBins   : default 4
%     .minPerCell  : min complete cycles per condition per bin. default 5
%
% OUTPUT struct
%   .cycles   : per-cycle table (Condition, DropletID, CycleInDroplet, StartTime, Period,
%               IntDur, dt, logNC0, logNCend, G, rate, R, DNA_FC)
%   .effects  : table of matched condition effects (Quantity, Effect, CILo, CIHi, P, N, InhMean)
%   .budget   : overall table (Term: s_ctrl, s_inh, ds, rate, reset, timing) with CI and FracOfDs
%               — slopes in log10 N/C per 100 min
%   .bins     : per-bin budget table (r, Rb, f, nu, s per condition; Shapley parts)
%   .opts

arguments
    nucTs       cell
    nucDataSets cell
    condNames   string
    opts.controlName string = ""
    opts.nBoot (1,1) double = 1000
    opts.binEdges double = []
    opts.nTimeBins (1,1) double = 4
    opts.minPerCell (1,1) double = 5
end
assert(numel(condNames)==2 && numel(nucTs)==2 && numel(nucDataSets)==2, ...
    "analyzeNuclearGrowth: exactly two conditions are required.");
if strlength(opts.controlName)==0, opts.controlName = condNames(1); end
ctrl = opts.controlName; inh = condNames(condNames~=ctrl);
assert(isscalar(inh), "controlName must be one of condNames.");

T = [armTable(nucTs{1}, nucDataSets{1}, condNames(1)); armTable(nucTs{2}, nucDataSets{2}, condNames(2))];
out.cycles = T; out.opts = opts;
hasDNA = any(isfinite(T.DNA_FC));

% ---- bins ----------------------------------------------------------------------
if isempty(opts.binEdges)
    tc = T.StartTime(T.Condition==ctrl & isfinite(T.StartTime));
    edges = prctile(tc, linspace(0,100,opts.nTimeBins+1));
else
    edges = opts.binEdges(:).';
end

% ---- point estimates -----------------------------------------------------------
qs = ["growthRate","interphaseDur","reset","dnaFC"];
est  = allEffects(T, ctrl, inh, edges, hasDNA);
bud  = budget(T, ctrl, inh, edges, opts.minPerCell);

% ---- droplet-cluster bootstrap -------------------------------------------------
rng(41, "twister");
rowsC = clusterRows(T.DropletID, T.Condition==ctrl);
rowsI = clusterRows(T.DropletID, T.Condition==inh);
bEff = nan(opts.nBoot, numel(qs));
bBud = nan(opts.nBoot, numel(bud.overall));
bBin = nan(opts.nBoot, size(bud.binParts,1), size(bud.binParts,2));
for b = 1:opts.nBoot
    Tb = T([drawRows(rowsC); drawRows(rowsI)], :);
    bEff(b,:) = allEffects(Tb, ctrl, inh, edges, hasDNA);
    bb = budget(Tb, ctrl, inh, edges, opts.minPerCell);
    bBud(b,:) = bb.overall;
    bBin(b,:,:) = bb.binParts;
end

% ---- effects table ---------------------------------------------------------------
ciE = prctile(bEff, [2.5 97.5], 1);
pE  = arrayfun(@(j) bootP(bEff(:,j)), 1:numel(qs));
N   = [nnz(isfinite(T.rate)); nnz(isfinite(T.IntDur)); nnz(isfinite(T.R)); nnz(isfinite(T.DNA_FC))];
inhMean = [mean(T.rate(T.Condition==inh), "omitnan"); mean(T.IntDur(T.Condition==inh), "omitnan"); ...
           mean(T.R(T.Condition==inh), "omitnan");    mean(T.DNA_FC(T.Condition==inh), "omitnan")];
out.effects = table(qs(:), est(:), ciE(1,:).', ciE(2,:).', pE(:), N, inhMean, ...
    'VariableNames', ["Quantity","Effect_ctrlMinusInh","CILo","CIHi","P","N","InhMean"]);
out.effects.Units = ["log10 N/C per min"; "min"; "log10 N/C"; "fold"];

% ---- budget tables ---------------------------------------------------------------
ciB = prctile(bBud, [2.5 97.5], 1);
terms = ["s_ctrl","s_inh","ds","rate","reset","timing"];
scale = 100;                                                  % per 100 min
ds = bud.overall(terms=="ds");
out.budget = table(terms(:), scale*bud.overall(:), scale*ciB(1,:).', scale*ciB(2,:).', ...
    bud.overall(:)./ds, 'VariableNames', ["Term","Estimate_per100min","CILo","CIHi","FracOfDs"]);
out.budget.FracOfDs(1:2) = NaN;
binT = bud.binTable;
ciBin = prctile(bBin, [2.5 97.5], 1);
partNames = ["ds","rate","reset","timing"];
for j = 1:numel(partNames)
    binT.(partNames(j)+"_lo") = scale*squeeze(ciBin(1,:,j)).';
    binT.(partNames(j)+"_hi") = scale*squeeze(ciBin(2,:,j)).';
end
out.bins = binT;
out.binEdges = edges;

% ---- report -----------------------------------------------------------------------
fprintf("== analyzeNuclearGrowth (control='%s') ==\n", ctrl);
fprintf("   complete cycles (G, R, P): %s=%d %s=%d\n", ctrl, ...
    nnz(T.Condition==ctrl & isfinite(T.G) & isfinite(T.R)), inh, nnz(T.Condition==inh & isfinite(T.G) & isfinite(T.R)));
fprintf("   matched condition effects (control - inhibitor):\n"); disp(out.effects);
fprintf("   per-time start-N/C slope budget (log10 N/C per 100 min; Shapley split of ds):\n"); disp(out.budget);
end

% =====================================================================
function e = allEffects(T, ctrl, inh, edges, hasDNA)
    e = nan(1,4);
    e(1) = matchedGap(T, "rate",   "logNC0",   ctrl, inh, edges);
    e(2) = matchedGap(T, "IntDur", "logNC0",   ctrl, inh, edges);
    e(3) = matchedGap(T, "R",      "logNCend", ctrl, inh, edges);
    if hasDNA, e(4) = matchedGap(T, "DNA_FC", "logNC0", ctrl, inh, edges); end
end

function g = matchedGap(T, yVar, xVar, ctrl, inh, edges)
%MATCHEDGAP  Curve-matched control - inhibitor gap in y at the inhibitor's x,
%   within start-time bins, averaged with control-count weights. The control curve
%   is clamped at its x range (never extrapolated beyond the edge value).
    ok = isfinite(T.(yVar)) & isfinite(T.(xVar)) & isfinite(T.StartTime);
    mc = ok & T.Condition==ctrl; mi = ok & T.Condition==inh;
    if nnz(mc) < 10 || nnz(mi) < 10, g = NaN; return; end
    fc = fitCurve(T.(xVar)(mc), T.(yVar)(mc));
    fi = fitCurve(T.(xVar)(mi), T.(yVar)(mi));
    nB = numel(edges)-1; gk = nan(nB,1); w = zeros(nB,1);
    for k = 1:nB
        inb = T.StartTime >= edges(k) & (T.StartTime < edges(k+1) | (k==nB & T.StartTime <= edges(k+1)));
        xi = T.(xVar)(mi & inb);
        nc = nnz(mc & inb);
        if numel(xi) < 3 || nc < 3, continue; end
        gk(k) = mean(evalCurve(fc, xi) - evalCurve(fi, xi));
        w(k)  = nc;
    end
    v = isfinite(gk) & w > 0;
    if ~any(v), g = NaN; else, g = sum(gk(v).*w(v)) / sum(w(v)); end
end

function f = fitCurve(x, y)
%FITCURVE  Tricube local-linear LOWESS (span 0.5) on a 60-point grid over x's range.
    n = numel(x); f = struct("grid",[0 1],"yhat",[NaN NaN]);
    if n < 5 || max(x) <= min(x), return; end
    g = linspace(min(x), max(x), 60); yh = nan(1,60); k = max(5, round(0.5*n));
    for i = 1:60
        [~, idx] = mink(abs(x - g(i)), k);
        xd = x(idx); yd = y(idx); dmax = max(abs(xd - g(i)));
        if dmax <= 0, yh(i) = mean(yd); continue; end
        w = (1 - (abs(xd - g(i))/dmax).^3).^3;
        sw = sum(w); mx = sum(w.*xd)/sw; my = sum(w.*yd)/sw; sxx = sum(w.*(xd-mx).^2);
        if sxx <= eps, yh(i) = my; else, yh(i) = my + sum(w.*(xd-mx).*(yd-my))/sxx*(g(i)-mx); end
    end
    f.grid = g; f.yhat = yh;
end

function v = evalCurve(f, xq)
    xq = min(max(xq(:).', f.grid(1)), f.grid(end));
    v = interp1(f.grid, f.yhat, xq, "linear");
end

function out = budget(T, ctrl, inh, edges, minPer)
%BUDGET  Per-bin N/C-slope factors per condition + exact 3-factor Shapley split.
    ok = isfinite(T.G) & isfinite(T.R) & isfinite(T.dt) & isfinite(T.Period) & T.Period > 0;
    nB = numel(edges)-1;
    fac = nan(nB, 2, 4);                   % [r Rb f nu] for ctrl (1) / inh (2)
    cnt = zeros(nB, 2);
    parts = nan(nB, 4);                    % ds, rate, reset, timing
    s = nan(nB, 2);
    for k = 1:nB
        inb = T.StartTime >= edges(k) & (T.StartTime < edges(k+1) | (k==nB & T.StartTime <= edges(k+1)));
        for a = 1:2
            arm = ctrl; if a == 2, arm = inh; end
            m = ok & inb & T.Condition==arm;
            cnt(k,a) = nnz(m);
            if cnt(k,a) < minPer, continue; end
            fac(k,a,:) = [sum(T.G(m))/sum(T.dt(m)), mean(T.R(m)), sum(T.dt(m))/sum(T.Period(m)), cnt(k,a)/sum(T.Period(m))];
            s(k,a) = fac(k,a,1)*fac(k,a,3) + fac(k,a,2)*fac(k,a,4);
        end
        if any(cnt(k,:) < minPer), continue; end
        parts(k,:) = shapley3(squeeze(fac(k,1,:)), squeeze(fac(k,2,:)));
    end
    valid = all(isfinite(parts), 2);
    w = cnt(:,1) .* valid;
    if sum(w) > 0
        ov = sum([s(valid,:), parts(valid,:)] .* w(valid), 1) ./ sum(w);
        out.overall = [ov(1), ov(2), ov(3), ov(4), ov(5), ov(6)];   % s_ctrl s_inh ds rate reset timing
    else
        out.overall = nan(1,6);
    end
    out.binParts = parts;
    out.binTable = table(edges(1:end-1).', edges(2:end).', cnt(:,1), cnt(:,2), ...
        fac(:,1,1), fac(:,2,1), fac(:,1,2), fac(:,2,2), fac(:,1,3), fac(:,2,3), fac(:,1,4), fac(:,2,4), ...
        100*s(:,1), 100*s(:,2), 100*parts(:,1), 100*parts(:,2), 100*parts(:,3), 100*parts(:,4), ...
        'VariableNames', ["tLo","tHi","n_ctrl","n_inh","r_ctrl","r_inh","R_ctrl","R_inh", ...
        "f_ctrl","f_inh","nu_ctrl","nu_inh","s_ctrl","s_inh","ds","rate","reset","timing"]);
end

function p = shapley3(fc, fi)
%SHAPLEY3  Exact Shapley split of s = r*f + R*nu between control (fc) and inhibitor
%   (fi) factor vectors [r R f nu]; players: rate {r}, reset {R}, timing {f, nu}.
    v = @(useR, useRes, useT) sval(pick(fc(1),fi(1),useR), pick(fc(2),fi(2),useRes), ...
                                   pick(fc(3),fi(3),useT), pick(fc(4),fi(4),useT));
    phi = zeros(1,3);
    for k = 1:3
        others = setdiff(1:3, k);
        for mask = 0:3
            S = others(logical(bitget(mask, 1:2)));
            wgt = factorial(numel(S)) * factorial(3-numel(S)-1) / factorial(3);
            on  = false(1,3); on(S) = true;
            off = on; on(k) = true;
            phi(k) = phi(k) + wgt * (v(on(1),on(2),on(3)) - v(off(1),off(2),off(3)));
        end
    end
    ds = v(true,true,true) - v(false,false,false);
    p = [ds, phi];
end

function x = pick(c, i, useCtrl)
    if useCtrl, x = c; else, x = i; end
end

function s = sval(r, R, f, nu)
    s = r*f + R*nu;
end

% =====================================================================
function G = armTable(T, dataSet, condName)
    tvn = string(T.Properties.VariableNames);
    need = ["Position","Droplet","CycleInDroplet","DropletID","StartNCvolRatio","EndNCvolRatio", ...
            "GrowthDtMin","InterphaseDurMin"];
    miss = need(~ismember(need, tvn));
    assert(isempty(miss), "%s: Nuc+ table missing column(s): %s (re-run extractShapeFeatures).", ...
        condName, strjoin(miss, ", "));
    if ismember("IsValidCycle", tvn), T = T(T.IsValidCycle, :); end

    c = dataSet.cycle;
    cvn = string(c.Properties.VariableNames);
    if ismember("IGNORED", cvn), c = c(c.IGNORED == 0, :); end
    cKey = string(c.POS_ID)+"_"+string(c.TRACK_ID)+"_"+string(c.CYCLE_ID);
    tKey = string(T.Position)+"_"+string(T.Droplet)+"_"+string(T.CycleInDroplet);
    [tf, loc] = ismember(tKey, cKey);
    n = height(T);
    st = nan(n,1); pe = nan(n,1); dna = nan(n,1);
    st(tf) = double(c.START_FRAME(loc(tf))) * dataSet.FrameToMin;
    pe(tf) = double(c.END_FRAME(loc(tf)) - c.START_FRAME(loc(tf))) * dataSet.FrameToMin;
    if ismember("DNA_FC_CYCLE", cvn), dna(tf) = c.DNA_FC_CYCLE(loc(tf)); end

    G = table();
    G.Condition      = repmat(string(condName), n, 1);
    G.DropletID      = string(T.DropletID);
    G.CycleInDroplet = double(T.CycleInDroplet);
    G.StartTime      = st;
    G.Period         = pe;
    G.IntDur         = double(T.InterphaseDurMin);
    G.dt             = double(T.GrowthDtMin);
    G.logNC0         = safeLog(T.StartNCvolRatio);
    G.logNCend       = safeLog(T.EndNCvolRatio);
    G.G              = G.logNCend - G.logNC0;
    G.rate           = G.G ./ G.dt;
    G.DNA_FC         = dna;
    G = G(isfinite(G.StartTime) & G.Period > 0, :);

    % mitotic reset: next cycle's start N/C in the same droplet
    key  = G.DropletID + "_" + string(G.CycleInDroplet);
    nKey = G.DropletID + "_" + string(G.CycleInDroplet + 1);
    [hasNext, nloc] = ismember(nKey, key);
    G.R = nan(height(G),1);
    G.R(hasNext) = G.logNC0(nloc(hasNext)) - G.logNCend(hasNext);
end

function y = safeLog(x)
    x = double(x); y = nan(size(x)); ok = x > 0 & isfinite(x); y(ok) = log10(x(ok));
end

function rows = clusterRows(ids, mask)
    idx = find(mask);
    [~, ~, g] = unique(ids(idx));
    rows = accumarray(g, idx, [], @(r) {r});
end

function r = drawRows(rows)
    r = vertcat(rows{randi(numel(rows), numel(rows), 1)});
end

function p = bootP(b)
    b = b(isfinite(b));
    if isempty(b), p = NaN; return; end
    p = min(max(2*min(mean(b<=0), mean(b>=0)), 1/(numel(b)+1)), 1);
end
