function out = analyzeNuclearLead(nucDatas, nucTs, nucDataSets, condNames, opts)
%ANALYZENUCLEARLEAD  Does the nucleus lead mitotic entry more when Chk1 is higher?
%
% Test of the hypothesis (H2): cytoplasmic Chk1 restrains Cdk1 activation, but
% cyclin B1 imports into the nucleus, so the nucleus reaches the local cyclin
% B1-Cdk1 level for M entry first — the nucleus rescues timing under inhibition.
% The Cdk1 FRET signal is measured separately in the nucleus (NucMean_RATIO) and the
% cytoplasm (CytMean_RATIO), but the nuclear signal ENDS at NEB while the M-phase
% Cdk1 peak comes after NEB, so a nuclear-vs-cytoplasmic half-activation lag is not
% defined. H2 is therefore tested with quantities available up to NEB. Per cycle
% (frames from extractShapeFeatures: InterphaseStartFrame = Cdk1 trough, NEB =
% InterphaseEndFrame from nuclear-volume loss, Peak2Frame = next Cdk1 peak):
%   fCytoNEB  : cytoplasmic activation progress at NEB,
%               (cyto(NEB) - cytoMin) / (cytoPeak - cytoMin)             [0..1]
%               H2 (higher Chk1): LOWER — the nucleus triggers entry before the
%               cytoplasm has caught up.
%   dNC       : rise of the nuclear-over-cytoplasmic activity during interphase,
%               [(nuc - cyto) late - (nuc - cyto) early] / (cytoPeak - cytoMin)
%               H2: HIGHER.
%   NEBtoPeak : minutes from NEB to the cytoplasmic/whole-droplet peak.
%               H2: LONGER (the cytoplasm catches up after the nucleus commits).
%   nucEarly  : nuclear activity in EARLY interphase on the same scale,
%               (nuc(early) - cytoMin) / (cytoPeak - cytoMin)
%               H2: HIGHER (cyclin B1-Cdk1 accumulates in the nucleus). Note dNC is
%               baseline-subtracted, so a sustained nuclear elevation does not show in it.
%   nucNEB    : nuclear activity just before NEB on the same scale. Not an H2 test by
%               itself: similar values in both arms would suggest NEB is triggered
%               when nuclear activity reaches a common level.
% Caveat: nuclear and cytoplasmic FRET ratios may carry a compartment offset that is
% not activity; nucEarly compares that offset+activity between arms, not absolute activity.
% cytoMin = min of the cytoplasmic trace over [trough, NEB]; cytoPeak = max of the
% cytoplasmic trace over [NEB, Peak2+1]; late/early/NEB values are medians over a
% window of opts.windowMin minutes (>= 2 frames) at the end/start of interphase.
%
% Comparison: high-Chk1 arm (opts.controlName) minus the other arm at MATCHED
% cycle-start N/C — LOWESS curves per arm, gap at the other arm's N/C within
% start-time bins, control-count weighted (same estimator as analyzeNuclearGrowth);
% droplet-cluster bootstrap CI/p. Also returns NEB-aligned mean traces (normalised by
% each cycle's cytoplasmic amplitude) for a direct look at nuclear lead.
%
% INPUTS
%   nucDatas    : 1x2 cell of loadPostprocessedBatch .nucData (nucMean_RATIO, cytMean_RATIO)
%   nucTs       : 1x2 cell of extractShapeFeatures tables (TraceRow, frames, StartNCvolRatio,
%                 DropletID, CycleInDroplet, Position, Droplet, IsValidCycle)
%   nucDataSets : 1x2 cell of dataSet structs (.cycle START_FRAME, .FrameToMin)
%   condNames   : 1x2 string; opts.controlName = the HIGH-Chk1 arm
%   opts (name-value)
%     .controlName : default condNames(1)
%     .windowMin   : early/late/NEB window length (min). default 10
%     .nBoot       : default 1000
%     .nTimeBins   : default 4
%     .alignMin    : [before after] minutes around NEB for aligned traces. default [60 40]
%
% OUTPUT struct
%   .cycles  : per-cycle table (Condition, DropletID, StartTime, logNC0, fCytoNEB, dNC,
%              NEBtoPeak, cytoAmp, IntDur)
%   .effects : table (Quantity, Gap_highMinusLow, CILo, CIHi, P, N, MedHigh, MedLow,
%              H2prediction)
%   .aligned : struct per arm: t (min rel. NEB), nucMed/cytoMed (+ q25/q75), n
%   .opts

arguments
    nucDatas    cell
    nucTs       cell
    nucDataSets cell
    condNames   string
    opts.controlName string = ""
    opts.windowMin (1,1) double = 10
    opts.nBoot (1,1) double = 1000
    opts.nTimeBins (1,1) double = 4
    opts.alignMin (1,2) double = [60 40]
end
assert(numel(condNames)==2, "analyzeNuclearLead: two conditions required.");
if strlength(opts.controlName)==0, opts.controlName = condNames(1); end
hi = opts.controlName; lo = condNames(condNames~=hi);

parts = cell(2,1); aligned = struct();
for a = 1:2
    [parts{a}, al] = armCycles(nucDatas{a}, nucTs{a}, nucDataSets{a}, condNames(a), opts);
    aligned.(matlab.lang.makeValidName(condNames(a))) = al;
end
T = vertcat(parts{:});
out.cycles = T; out.aligned = aligned; out.opts = opts;

% start-time bins from the high arm
th = T.StartTime(T.Condition==hi & isfinite(T.StartTime));
edges = prctile(th, linspace(0,100,opts.nTimeBins+1));

qs   = ["fCytoNEB","dNC","NEBtoPeak","nucEarly","nucNEB"];
pred = ["lower (<0)","higher (>0)","longer (>0)","higher (>0)","(common level?)"];
est = arrayfun(@(q) matchedGap(T, q, hi, lo, edges), qs);

rng(61, "twister");
rH = clusterRows(T.DropletID, T.Condition==hi); rL = clusterRows(T.DropletID, T.Condition==lo);
bs = nan(opts.nBoot, numel(qs));
for b = 1:opts.nBoot
    Tb = T([drawRows(rH); drawRows(rL)], :);
    bs(b,:) = arrayfun(@(q) matchedGap(Tb, q, hi, lo, edges), qs);
end
ci = prctile(bs, [2.5 97.5], 1);
P  = arrayfun(@(j) bootP(bs(:,j)), 1:numel(qs));
N  = arrayfun(@(q) nnz(isfinite(T.(q)) & isfinite(T.logNC0)), qs);
mH = arrayfun(@(q) median(T.(q)(T.Condition==hi), "omitnan"), qs);
mL = arrayfun(@(q) median(T.(q)(T.Condition==lo), "omitnan"), qs);
out.effects = table(qs(:), est(:), ci(1,:).', ci(2,:).', P(:), N(:), mH(:), mL(:), pred(:), ...
    'VariableNames', ["Quantity","Gap_highMinusLow","CILo","CIHi","P","N","MedHigh","MedLow","H2prediction"]);

fprintf("== analyzeNuclearLead (high-Chk1 arm = '%s' vs '%s') ==\n", hi, lo);
fprintf("   cycles with all measures: %s=%d %s=%d\n", hi, nnz(T.Condition==hi & isfinite(T.fCytoNEB) & isfinite(T.dNC)), ...
    lo, nnz(T.Condition==lo & isfinite(T.fCytoNEB) & isfinite(T.dNC)));
disp(out.effects);
end

% =====================================================================
function [G, al] = armCycles(nucData, T, dataSet, condName, opts)
    dtm = dataSet.FrameToMin;
    W   = max(2, round(opts.windowMin / dtm));
    nu  = nucData.nucMean_RATIO; cy = nucData.cytMean_RATIO;
    nT  = size(cy, 2);
    if ismember("IsValidCycle", string(T.Properties.VariableNames)), T = T(T.IsValidCycle, :); end
    n = height(T);
    fC = nan(n,1); dNC = nan(n,1); ntp = nan(n,1); amp = nan(n,1); idur = nan(n,1);
    nE = nan(n,1); nN = nan(n,1);
    kB = round(opts.alignMin(1)/dtm); kA = round(opts.alignMin(2)/dtm);
    AN = nan(n, kB+kA+1); AC = AN;
    for c = 1:n
        row = T.TraceRow(c); f0 = T.InterphaseStartFrame(c); fN = T.InterphaseEndFrame(c); f2 = T.Peak2Frame(c);
        if any(isnan([row f0 fN f2])), continue; end
        row = round(row); f0 = round(f0); fN = round(fN); f2 = min(nT, round(f2));
        if fN - f0 < 2*W || f2 < fN, continue; end
        cyI = cy(row, f0:fN); nuI = nu(row, f0:fN);
        cMin = min(cyI, [], "omitnan");
        cPk  = max(cy(row, fN:min(nT, f2+1)), [], "omitnan");
        a = cPk - cMin;
        if ~(isfinite(a) && a > 0), continue; end
        cN = median(cy(row, max(f0, fN-W+1):fN), "omitnan");
        d  = nuI - cyI;
        early = median(d(1:W), "omitnan"); late = median(d(end-W+1:end), "omitnan");
        fC(c)  = (cN - cMin) / a;
        dNC(c) = (late - early) / a;
        ntp(c) = (f2 - fN) * dtm;
        amp(c) = a; idur(c) = (fN - f0) * dtm;
        nE(c) = (median(nuI(1:W), "omitnan") - cMin) / a;
        nN(c) = (median(nuI(end-W+1:end), "omitnan") - cMin) / a;
        % NEB-aligned normalised traces
        idx = (fN-kB):(fN+kA);
        okI = idx >= 1 & idx <= nT;
        tc = nan(1, numel(idx)); tn = tc;
        tc(okI) = (cy(row, idx(okI)) - cMin) / a;
        tn(okI) = (nu(row, idx(okI)) - cMin) / a;
        tn(idx > fN) = NaN;                                  % no nucleus after NEB
        tc(idx < f0) = NaN; tn(idx < f0) = NaN;              % stay within this cycle
        AC(c,:) = tc; AN(c,:) = tn;
    end
    % start time + start N/C
    cyc = dataSet.cycle;
    ck = string(cyc.POS_ID)+"_"+string(cyc.TRACK_ID)+"_"+string(cyc.CYCLE_ID);
    tk = string(T.Position)+"_"+string(T.Droplet)+"_"+string(T.CycleInDroplet);
    [tf, loc] = ismember(tk, ck);
    st = nan(n,1); st(tf) = double(cyc.START_FRAME(loc(tf))) * dtm;
    nc0 = double(T.StartNCvolRatio); lnc = nan(n,1); lnc(nc0 > 0) = log10(nc0(nc0 > 0));
    G = table(repmat(string(condName), n, 1), string(T.DropletID), double(T.CycleInDroplet), st, lnc, ...
        fC, dNC, ntp, nE, nN, amp, idur, 'VariableNames', ["Condition","DropletID","CycleInDroplet","StartTime", ...
        "logNC0","fCytoNEB","dNC","NEBtoPeak","nucEarly","nucNEB","cytoAmp","IntDur"]);
    good = isfinite(G.fCytoNEB);
    al = struct("t", (-kB:kA) * dtm, ...
        "nucMed", median(AN(good,:), 1, "omitnan"), "nucQ25", prctile(AN(good,:), 25, 1), "nucQ75", prctile(AN(good,:), 75, 1), ...
        "cytoMed", median(AC(good,:), 1, "omitnan"), "cytoQ25", prctile(AC(good,:), 25, 1), "cytoQ75", prctile(AC(good,:), 75, 1), ...
        "n", nnz(good));
end

function g = matchedGap(T, yVar, hi, lo, edges)
    ok = isfinite(T.(yVar)) & isfinite(T.logNC0) & isfinite(T.StartTime);
    mh = ok & T.Condition==hi; ml = ok & T.Condition==lo;
    if nnz(mh) < 10 || nnz(ml) < 10, g = NaN; return; end
    fh = fitCurve(T.logNC0(mh), T.(yVar)(mh)); fl = fitCurve(T.logNC0(ml), T.(yVar)(ml));
    nB = numel(edges)-1; gk = nan(nB,1); w = zeros(nB,1);
    for k = 1:nB
        inb = T.StartTime >= edges(k) & (T.StartTime < edges(k+1) | (k==nB & T.StartTime <= edges(k+1)));
        xl = T.logNC0(ml & inb); nh = nnz(mh & inb);
        if numel(xl) < 3 || nh < 3, continue; end
        gk(k) = mean(evalCurve(fh, xl) - evalCurve(fl, xl)); w(k) = nh;
    end
    v = isfinite(gk) & w > 0;
    if ~any(v), g = NaN; else, g = sum(gk(v).*w(v)) / sum(w(v)); end
end

function f = fitCurve(x, y)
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

function rows = clusterRows(ids, mask)
    idx = find(mask); [~, ~, g] = unique(ids(idx));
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
