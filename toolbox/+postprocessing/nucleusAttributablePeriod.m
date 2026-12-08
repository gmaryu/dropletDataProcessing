function out = nucleusAttributablePeriod(nucT, cytT, condNames, opts)
%NUCLEUSATTRIBUTABLEPERIOD  Period ADDED BY THE NUCLEUS vs cycle-start N/C, per arm.
%
% For each condition arm, the nucleus-free baseline is that arm's own Nuc(-) period
% as a smooth function of cycle start time, g_arm(t) (LOWESS). Each Nuc(+) cycle's
% nucleus-attributable period is
%       dP = P(Nuc+) - g_arm(StartTime)
% which removes (i) any nucleus-INDEPENDENT effect of the treatment (the A term of
% decomposeChk1NuclearPeriod) and (ii) the slow lengthening of the nucleus-free
% oscillator with time after encapsulation. dP is then smoothed against the
% cycle-start N/C per arm, f_arm(x), x = log10 start N/C.
%
% If f_high and f_low coincide, the way the period grows with N/C does not depend on
% the treatment (no treatment x nucleus term at fixed N/C — the B1 term). The gap
% summary mean_low[f_high(x) - f_low(x)] (low-arm cycles, the high curve clamped at
% its x range) is this panel's analogue of B1 (not time-binned, so close to but not
% identical with the decomposition's B1, whose N/C curves pool cycles from
% different times; see paper07c header).
%
% Assumes the nucleus effect ADDS to the cytoplasmic period. Nuc(+) cycles whose
% start time is outside the arm's Nuc(-) start-time range (opts.timePct) are dropped
% rather than extrapolated.
%
% INPUTS
%   nucT : Nuc(+) per-cycle table (Condition, DropletID, StartTime, Period, logNC),
%          e.g. decomposeChk1NuclearPeriod .nuc / cycles_nuc.csv
%   cytT : Nuc(-) per-cycle table (Condition, DropletID, StartTime, Period),
%          e.g. .cyt / cycles_cyt.csv
%   condNames : 1x2 string [high low], e.g. ["control","inhibitor"]
%   opts (name-value)
%     .nBoot   : droplet-cluster bootstrap resamples (4 groups resampled). default 1000
%     .span    : LOWESS fraction for dP vs log N/C. default 0.5
%     .spanT   : LOWESS fraction for the Nuc(-) baseline vs time. default 0.3
%     .gridN   : grid points. default 60
%     .timePct : Nuc(-) start-time percentiles defining the baseline support. default [1 99]
%
% OUTPUT struct
%   .cycles : Nuc(+) cycles kept, with Baseline and dP
%   .curves : xGrid (log10), f_high/f_low (+ _lo/_hi 95% bands), diff (+ _lo/_hi)
%   .gap    : [estimate lo hi] of mean_low[f_high - f_low]  (min)
%   .baseline : struct per arm with tGrid / g (Nuc(-) period vs time)
%   .n      : counts (Nuc+ kept per arm, Nuc- per arm)
%   .condNames, .opts

arguments
    nucT table
    cytT table
    condNames (1,2) string
    opts.nBoot (1,1) double = 1000
    opts.span (1,1) double = 0.5
    opts.spanT (1,1) double = 0.3
    opts.gridN (1,1) double = 60
    opts.timePct (1,2) double = [1 99]
end
nucT.Condition = string(nucT.Condition); nucT.DropletID = string(nucT.DropletID);
cytT.Condition = string(cytT.Condition); cytT.DropletID = string(cytT.DropletID);
nucT = nucT(ismember(nucT.Condition, condNames) & isfinite(nucT.logNC) & isfinite(nucT.Period), :);
cytT = cytT(ismember(cytT.Condition, condNames) & isfinite(cytT.Period) & isfinite(cytT.StartTime), :);

xg  = linspace(min(nucT.logNC), max(nucT.logNC), opts.gridN);
est = computeOnce(nucT, cytT, condNames, xg, opts);

rng(53, "twister");
grp = cell(1,4);
grp{1} = clusterRows(nucT.DropletID, nucT.Condition==condNames(1));
grp{2} = clusterRows(nucT.DropletID, nucT.Condition==condNames(2));
grp{3} = clusterRows(cytT.DropletID, cytT.Condition==condNames(1));
grp{4} = clusterRows(cytT.DropletID, cytT.Condition==condNames(2));
bH = nan(opts.nBoot, opts.gridN); bL = bH; bD = bH; bGap = nan(opts.nBoot,1);
for b = 1:opts.nBoot
    nb = nucT([drawRows(grp{1}); drawRows(grp{2})], :);
    cb = cytT([drawRows(grp{3}); drawRows(grp{4})], :);
    r = computeOnce(nb, cb, condNames, xg, opts);
    bH(b,:) = r.fH; bL(b,:) = r.fL; bD(b,:) = r.fH - r.fL; bGap(b) = r.gap;
end

out = struct();
out.cycles = est.cycles;
out.curves = struct("xGrid", xg, ...
    "f_high", est.fH, "f_high_lo", prctile(bH,2.5,1), "f_high_hi", prctile(bH,97.5,1), ...
    "f_low",  est.fL, "f_low_lo",  prctile(bL,2.5,1), "f_low_hi",  prctile(bL,97.5,1), ...
    "diff", est.fH - est.fL, "diff_lo", prctile(bD,2.5,1), "diff_hi", prctile(bD,97.5,1));
out.gap = [est.gap, prctile(bGap, [2.5 97.5])];
out.baseline = est.baseline;
out.n = struct("nucHigh", nnz(est.cycles.Condition==condNames(1)), "nucLow", nnz(est.cycles.Condition==condNames(2)), ...
               "cytHigh", nnz(cytT.Condition==condNames(1)), "cytLow", nnz(cytT.Condition==condNames(2)));
out.condNames = condNames;
out.opts = opts;
fprintf("nucleusAttributablePeriod: Nuc+ kept %s=%d %s=%d | gap (high-low at same N/C) = %+.1f [%+.1f, %+.1f] min\n", ...
    condNames(1), out.n.nucHigh, condNames(2), out.n.nucLow, out.gap(1), out.gap(2), out.gap(3));
end

% =====================================================================
function r = computeOnce(nucT, cytT, condNames, xg, opts)
    parts = cell(2,1); f = cell(2,1); base = cell(2,1);
    for a = 1:2
        c = cytT(cytT.Condition==condNames(a), :);
        tLo = prctile(c.StartTime, opts.timePct(1)); tHi = prctile(c.StartTime, opts.timePct(2));
        g = fitCurve(c.StartTime, c.Period, opts.spanT, opts.gridN);
        n = nucT(nucT.Condition==condNames(a) & nucT.StartTime >= tLo & nucT.StartTime <= tHi, :);
        n.Baseline = evalCurve(g, n.StartTime).';
        n.dP = n.Period - n.Baseline;
        parts{a} = n;
        f{a} = fitCurve(n.logNC, n.dP, opts.span, opts.gridN);
        base{a} = struct("tGrid", g.grid, "g", g.yhat);
    end
    fH = evalCurve(f{1}, xg); fH(xg < f{1}.grid(1) | xg > f{1}.grid(end)) = NaN;
    fL = evalCurve(f{2}, xg); fL(xg < f{2}.grid(1) | xg > f{2}.grid(end)) = NaN;
    xl = parts{2}.logNC;
    r.gap = mean(evalCurve(f{1}, xl) - evalCurve(f{2}, xl), "omitnan");
    r.fH = fH; r.fL = fL;
    r.cycles = [parts{1}; parts{2}];
    r.baseline = struct(char(condNames(1)), base{1}, char(condNames(2)), base{2});
end

function f = fitCurve(x, y, span, gridN)
%FITCURVE  Tricube local-linear LOWESS on a grid over x's own range.
    x = x(:); y = y(:); ok = isfinite(x) & isfinite(y); x = x(ok); y = y(ok);
    f = struct("grid", [0 1], "yhat", [NaN NaN]);
    n = numel(x);
    if n < 5 || max(x) <= min(x), return; end
    g = linspace(min(x), max(x), gridN); yh = nan(1, gridN); k = max(5, round(span*n));
    for i = 1:gridN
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
%EVALCURVE  Row output; queries clamped to the curve's x range.
    xq = min(max(xq(:).', f.grid(1)), f.grid(end));
    v = interp1(f.grid, f.yhat, xq, "linear");
end

function rows = clusterRows(ids, mask)
    idx = find(mask);
    [~, ~, g] = unique(ids(idx));
    rows = accumarray(g, idx, [], @(r) {r});
end

function r = drawRows(rows)
    r = vertcat(rows{randi(numel(rows), numel(rows), 1)});
end
