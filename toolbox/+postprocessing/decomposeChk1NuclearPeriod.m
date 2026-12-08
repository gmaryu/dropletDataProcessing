function out = decomposeChk1NuclearPeriod(nucTs, nucDataSets, cytDataSets, condNames, opts)
%DECOMPOSECHK1NUCLEARPERIOD  How much of the cell-cycle period lengthening is due
% to Chk1 signalling vs to the nucleus (nuclear size / N/C) itself?
%
% DESIGN: a 2x2 factorial {Nuc(-), Nuc(+)} x {control, Chk1 inhibitor} compared at
% MATCHED cycle start time, with the Nuc(+) arm further decomposed along the cycle-
% START N/C axis. The reference is the "stripped" state: no nucleus, no Chk1
% (Nuc(-) inhibitor). The control Nuc(+) lengthening over that reference,
%       L = P(nuc,ctrl) - P(cyt,inh),
% is split exactly (per start-time bin, then averaged) into:
%   A     Chk1, nucleus-INDEPENDENT     = P(cyt,ctrl) - P(cyt,inh)
%         (Chk1 baseline activity, or an effect of the sperm-added extract itself —
%          these two are not separable without a sperm-free extract)
%   C     nucleus, Chk1-INDEPENDENT     = P(nuc,inh) - P(cyt,inh)
%   B     Chk1 x nucleus interaction    = L - A - C
%         = the part of the nuclear lengthening that disappears under Chk1 inhibition,
%   and B is split with the N/C curves f_ctrl(x), f_inh(x) (x = log10 start N/C):
%   B1    Chk1 effect at FIXED geometry beyond the nucleus-free baseline
%         = mean_inh[f_ctrl(x) - f_inh(x)] - A        (e.g. replication-stress checkpoint)
%   B2    effect of the N/C DIFFERENCE between arms (control nuclei sit further along
%         the shared curve)  = mean_ctrl f_ctrl(x) - mean_inh f_ctrl(x)
%   resid lack-of-fit of the smooth curves  (B = B1 + B2 + resid, exactly)
% So  L = A + B1 + B2 + resid + C.  Composite answers:
%   Chk1 signalling (direct)     = A + B1
%   nuclear size / N/C mediated  = B2 + C
% B2 is causally downstream of the inhibitor (the inhibitor changes the N/C that is
% reached, possibly via the cycle-to-cycle feedback longer interphase -> bigger
% nucleus), but it acts THROUGH nuclear size; report it separately, don't hide it.
%
% WHY START N/C: the interphase-MEAN N/C grows with the cycle's own duration
% (reverse causation period -> size). The start value (fixed window after the
% interphase-start trough, added by extractShapeFeatures as StartNCvolRatio) is set
% before the cycle's length is known. opts.ncVar lets the interphase mean be run as
% a sensitivity comparison.
%
% Direct/indirect are evaluated so the INHIBITOR curve is never extrapolated: the
% control curve is evaluated at the inhibitor's N/C (clamped to the control range if
% outside — the clamped fraction is reported), the inhibitor curve only on its own data.
%
% INPUTS
%   nucTs       : 1x2 cell of extractShapeFeatures tables (Nuc+), each with
%                 Position, Droplet, CycleInDroplet, DropletID, IsValidCycle, ncVar.
%   nucDataSets : 1x2 cell of Nuc(+) dataSet structs (.cycle START_FRAME/END_FRAME).
%   cytDataSets : 1x2 cell of Nuc(-) dataSet structs (.cycle START_FRAME/END_FRAME).
%   condNames   : 1x2 string, e.g. ["control","inhibitor"].
%   opts (name-value)
%     .controlName : the Chk1-active arm. default condNames(1)
%     .ncVar       : N/C column of nucTs. default "StartNCvolRatio"
%     .nBoot       : droplet-cluster bootstrap resamples. default 1000
%     .nTimeBins   : start-time bins (quantiles of control Nuc+ start). default 4
%     .span        : LOWESS neighbourhood fraction for the N/C curves. default 0.5
%     .gridN       : curve grid points. default 60
%     .supportPct  : percentiles defining the common start-time support. default [2.5 97.5]
%     .minPerCell  : min cycles per group per bin (else the bin is dropped). default 5
%
% OUTPUT struct
%   .nuc, .cyt  : per-cycle tables (Condition, DropletID, StartTime, Period[, NC0, logNC])
%   .overall    : table Term, Estimate, CILo, CIHi, FracOfL (A,B1,B2,resid,C,L, the
%                 Nuc+ gap G, direct, indirect, Chk1_direct=A+B1, NucSize=B2+C)
%   .bins       : per start-time bin table of the same terms + group means / counts
%   .curves     : xGrid, f_ctrl/f_inh (+ lo/hi bands), diff (+ lo/hi) on the overlap
%   .info       : time support, bin edges, clamped fraction, dropped counts
%   .opts

arguments
    nucTs       cell
    nucDataSets cell
    cytDataSets cell
    condNames   string
    opts.controlName string = ""
    opts.ncVar (1,1) string = "StartNCvolRatio"
    opts.nBoot (1,1) double = 1000
    opts.nTimeBins (1,1) double = 4
    opts.span (1,1) double = 0.5
    opts.gridN (1,1) double = 60
    opts.supportPct (1,2) double = [2.5 97.5]
    opts.minPerCell (1,1) double = 5
end
assert(numel(condNames)==2 && numel(nucTs)==2 && numel(nucDataSets)==2 && numel(cytDataSets)==2, ...
    "decomposeChk1NuclearPeriod: exactly two conditions (control, inhibitor) are required.");
if strlength(opts.controlName)==0, opts.controlName = condNames(1); end
ctrl = opts.controlName;
inh  = condNames(condNames~=ctrl);
assert(isscalar(inh), "controlName must be one of condNames.");

% ---- per-cycle tables --------------------------------------------------------
nucT = [nucArm(nucTs{1}, nucDataSets{1}, condNames(1), opts.ncVar); ...
        nucArm(nucTs{2}, nucDataSets{2}, condNames(2), opts.ncVar)];
cytT = [cytArm(cytDataSets{1}, condNames(1)); cytArm(cytDataSets{2}, condNames(2))];
out.nuc = nucT; out.cyt = cytT; out.opts = opts;

% ---- common start-time support + bins (fixed for the bootstrap) -------------
tSets = {nucT.StartTime(nucT.Condition==ctrl), nucT.StartTime(nucT.Condition==inh), ...
         cytT.StartTime(cytT.Condition==ctrl), cytT.StartTime(cytT.Condition==inh)};
assert(all(cellfun(@numel, tSets) >= opts.minPerCell), ...
    "decomposeChk1NuclearPeriod: a Nuc(+/-) x condition group has too few cycles.");
tLo = max(cellfun(@(t) prctile(t, opts.supportPct(1)), tSets));
tHi = min(cellfun(@(t) prctile(t, opts.supportPct(2)), tSets));
assert(tHi > tLo, "decomposeChk1NuclearPeriod: no common start-time support across the 4 groups.");
tRef  = tSets{1}(tSets{1}>=tLo & tSets{1}<=tHi);            % control Nuc+ start times
edges = prctile(tRef, linspace(0, 100, opts.nTimeBins+1));
edges(1) = tLo; edges(end) = tHi;

% ---- point estimate ----------------------------------------------------------
xAll  = nucT.logNC;
xPlot = linspace(min(xAll), max(xAll), opts.gridN);
est = computeAll(nucT, cytT, ctrl, inh, edges, xPlot, opts);

% ---- droplet-cluster bootstrap (resample droplets within each of the 4 groups) -
rng(31, "twister");
nucCR = clusterRows(nucT.DropletID, nucT.Condition==ctrl);
nucIR = clusterRows(nucT.DropletID, nucT.Condition==inh);
cytCR = clusterRows(cytT.DropletID, cytT.Condition==ctrl);
cytIR = clusterRows(cytT.DropletID, cytT.Condition==inh);
nTerms = numel(est.termNames);
bootOverall = nan(opts.nBoot, nTerms);
bootBins    = nan(opts.nBoot, opts.nTimeBins, nTerms);
bootFc = nan(opts.nBoot, opts.gridN); bootFi = bootFc; bootD = bootFc;
for b = 1:opts.nBoot
    nb = nucT([drawRows(nucCR); drawRows(nucIR)], :);
    cb = cytT([drawRows(cytCR); drawRows(cytIR)], :);
    r = computeAll(nb, cb, ctrl, inh, edges, xPlot, opts);
    bootOverall(b,:)  = r.overall;
    bootBins(b,:,:)   = r.binTerms;
    bootFc(b,:) = r.fcPlot; bootFi(b,:) = r.fiPlot; bootD(b,:) = r.diffPlot;
end

% ---- assemble outputs ---------------------------------------------------------
ci = prctile(bootOverall, [2.5 97.5], 1);
L  = est.overall(est.termNames=="L");
Term = est.termNames(:);
Estimate = est.overall(:);
out.overall = table(Term, Estimate, ci(1,:).', ci(2,:).', Estimate./L, ...
    'VariableNames', ["Term","Estimate","CILo","CIHi","FracOfL"]);

binCI = prctile(bootBins, [2.5 97.5], 1);                      % 2 x nBins x nTerms
B = est.binTable;
for j = 1:nTerms
    B.(est.termNames(j)+"_lo") = squeeze(binCI(1,:,j)).';
    B.(est.termNames(j)+"_hi") = squeeze(binCI(2,:,j)).';
end
out.bins = B;

out.curves = struct("xGrid", xPlot, ...
    "f_ctrl", est.fcPlot, "f_ctrl_lo", prctile(bootFc,2.5,1), "f_ctrl_hi", prctile(bootFc,97.5,1), ...
    "f_inh",  est.fiPlot, "f_inh_lo",  prctile(bootFi,2.5,1), "f_inh_hi",  prctile(bootFi,97.5,1), ...
    "diff",   est.diffPlot, "diff_lo", prctile(bootD,2.5,1),  "diff_hi",   prctile(bootD,97.5,1), ...
    "A", est.overall(est.termNames=="A"), "A_lo", ci(1,est.termNames=="A"), "A_hi", ci(2,est.termNames=="A"));

out.info = struct("timeSupport", [tLo tHi], "binEdges", edges, ...
    "clampedFracInh", est.clampedFrac, "nBinsUsed", nnz(est.binValid), ...
    "nNuc", [nnz(nucT.Condition==ctrl) nnz(nucT.Condition==inh)], ...
    "nCyt", [nnz(cytT.Condition==ctrl) nnz(cytT.Condition==inh)], "nBoot", opts.nBoot);

% ---- report -------------------------------------------------------------------
fprintf("== decomposeChk1NuclearPeriod (N/C = %s, control='%s') ==\n", opts.ncVar, ctrl);
fprintf("   cycles: Nuc+ %s=%d %s=%d | Nuc- %s=%d %s=%d | start-time support [%.0f, %.0f] min, %d bins used\n", ...
    ctrl, out.info.nNuc(1), inh, out.info.nNuc(2), ctrl, out.info.nCyt(1), inh, out.info.nCyt(2), ...
    tLo, tHi, out.info.nBinsUsed);
fprintf("   inhibitor cycles outside the control N/C range (clamped): %.1f%%\n", 100*est.clampedFrac);
disp(out.overall);
end

% =====================================================================
% Core computation (shared by point estimate and bootstrap)
% =====================================================================

function r = computeAll(nucT, cytT, ctrl, inh, edges, xPlot, opts)
    isC = nucT.Condition==ctrl;  isI = nucT.Condition==inh;
    fc = fitCurve(nucT.logNC(isC), nucT.Period(isC), opts.span, opts.gridN);
    fi = fitCurve(nucT.logNC(isI), nucT.Period(isI), opts.span, opts.gridN);

    termNames = ["A","B1","B2","resid","C","L","G","direct","indirect","Chk1_direct","NucSize"];
    nBins = numel(edges)-1;
    binTerms = nan(nBins, numel(termNames));
    means = nan(nBins, 4); counts = zeros(nBins, 4);
    clampN = 0; inhN = 0;
    for k = 1:nBins
        inNuc = inBin(nucT.StartTime, edges, k);
        inCyt = inBin(cytT.StartTime, edges, k);
        pnc = nucT.Period(isC & inNuc);            xc = nucT.logNC(isC & inNuc);
        pni = nucT.Period(isI & inNuc);            xi = nucT.logNC(isI & inNuc);
        pcc = cytT.Period(cytT.Condition==ctrl & inCyt);
        pci = cytT.Period(cytT.Condition==inh  & inCyt);
        counts(k,:) = [numel(pnc) numel(pni) numel(pcc) numel(pci)];
        if any(counts(k,:) < opts.minPerCell), continue; end
        means(k,:) = [mean(pnc) mean(pni) mean(pcc) mean(pci)];

        A = means(k,3) - means(k,4);
        C = means(k,2) - means(k,4);
        L = means(k,1) - means(k,4);
        G = means(k,1) - means(k,2);
        [fcAtXi, clamped] = evalCurve(fc, xi);
        direct   = mean(fcAtXi - evalCurve(fi, xi));
        indirect = mean(evalCurve(fc, xc)) - mean(fcAtXi);
        resid = G - direct - indirect;
        B1 = direct - A;
        B2 = indirect;
        binTerms(k,:) = [A, B1, B2, resid, C, L, G, direct, indirect, A+B1, B2+C];
        clampN = clampN + nnz(clamped); inhN = inhN + numel(xi);
    end
    binValid = all(isfinite(binTerms), 2);
    w = counts(:,1) .* binValid;                   % weight bins by control Nuc+ cycles
    if sum(w) > 0
        overall = sum(binTerms(binValid,:) .* w(binValid), 1) ./ sum(w);
    else
        overall = nan(1, numel(termNames));
    end

    % curves on the common plotting grid (NaN outside each arm's own support)
    fcPlot = evalCurve(fc, xPlot); fcPlot(xPlot<fc.grid(1) | xPlot>fc.grid(end)) = NaN;
    fiPlot = evalCurve(fi, xPlot); fiPlot(xPlot<fi.grid(1) | xPlot>fi.grid(end)) = NaN;

    r = struct();
    r.termNames = termNames;
    r.overall   = overall;
    r.binTerms  = binTerms;
    r.binValid  = binValid;
    r.fcPlot = fcPlot; r.fiPlot = fiPlot; r.diffPlot = fcPlot - fiPlot;
    r.clampedFrac = clampN / max(inhN, 1);
    bt = array2table(binTerms, 'VariableNames', termNames);
    grp = table(edges(1:end-1).', edges(2:end).', counts(:,1), counts(:,2), counts(:,3), counts(:,4), ...
        means(:,1), means(:,2), means(:,3), means(:,4), ...
        'VariableNames', ["tLo","tHi","n_nucCtrl","n_nucInh","n_cytCtrl","n_cytInh", ...
                          "P_nucCtrl","P_nucInh","P_cytCtrl","P_cytInh"]);
    r.binTable = [grp, bt];
end

function tf = inBin(t, edges, k)
    if k < numel(edges)-1
        tf = t >= edges(k) & t < edges(k+1);
    else
        tf = t >= edges(k) & t <= edges(k+1);
    end
end

% =====================================================================
% Per-arm tables
% =====================================================================

function G = nucArm(T, dataSet, condName, ncVar)
%NUCARM  Nuc(+) valid cycles -> {Condition, DropletID, StartTime, Period, NC0, Phase, logNC}.
%   Phase = T.PhasePred when present (context only, not used by the decomposition).
    tvn = string(T.Properties.VariableNames);
    need = ["Position","Droplet","CycleInDroplet","DropletID", ncVar];
    miss = need(~ismember(need, tvn));
    assert(isempty(miss), "%s: Nuc+ table missing column(s): %s (re-run extractShapeFeatures).", ...
        condName, strjoin(miss, ", "));
    if ismember("IsValidCycle", tvn), T = T(T.IsValidCycle, :); end
    c = cycleTable(dataSet);
    cKey = string(c.POS_ID)+"_"+string(c.TRACK_ID)+"_"+string(c.CYCLE_ID);
    tKey = string(T.Position)+"_"+string(T.Droplet)+"_"+string(T.CycleInDroplet);
    [tf, loc] = ismember(tKey, cKey);
    n = height(T);
    st = nan(n,1); pe = nan(n,1);
    st(tf) = c.StartTime(loc(tf)); pe(tf) = c.Period(loc(tf));
    ph = nan(n,1);
    if ismember("PhasePred", tvn), ph = double(T.PhasePred); end
    G = table(repmat(string(condName), n, 1), string(T.DropletID), st, pe, double(T.(char(ncVar))), ph, ...
        'VariableNames', ["Condition","DropletID","StartTime","Period","NC0","Phase"]);
    G = G(isfinite(G.StartTime) & G.Period > 0 & isfinite(G.Period) & G.NC0 > 0, :);
    G.logNC = log10(G.NC0);
end

function G = cytArm(dataSet, condName)
%CYTARM  Nuc(-) cycles -> {Condition, DropletID, StartTime, Period}.
    c = cycleTable(dataSet);
    G = table(repmat(string(condName), height(c), 1), ...
        "cyt_" + string(c.POS_ID) + "_" + string(c.TRACK_ID), c.StartTime, c.Period, ...
        'VariableNames', ["Condition","DropletID","StartTime","Period"]);
    G = G(isfinite(G.StartTime) & G.Period > 0 & isfinite(G.Period), :);
end

function c = cycleTable(dataSet)
%CYCLETABLE  dataSet.cycle (not IGNORED, droplet not IGNORED) + StartTime/Period (min).
%   Period = (END_FRAME - START_FRAME) * FrameToMin, the same definition for Nuc+/-.
    c = dataSet.cycle;
    cvn = string(c.Properties.VariableNames);
    assert(all(ismember(["POS_ID","TRACK_ID","START_FRAME","END_FRAME"], cvn)), ...
        "dataSet.cycle needs POS_ID/TRACK_ID/START_FRAME/END_FRAME.");
    if ismember("IGNORED", cvn), c = c(c.IGNORED == 0, :); end
    if isfield(dataSet, "info") && ismember("IGNORED", string(dataSet.info.Properties.VariableNames))
        okD = dataSet.info(dataSet.info.IGNORED == 0, :);
        keep = ismember(string(c.POS_ID)+"_"+string(c.TRACK_ID), string(okD.POS_ID)+"_"+string(okD.TRACK_ID));
        c = c(keep, :);
    end
    if ~ismember("CYCLE_ID", cvn), c.CYCLE_ID = nan(height(c),1); end
    c.StartTime = double(c.START_FRAME) * dataSet.FrameToMin;
    c.Period    = double(c.END_FRAME - c.START_FRAME) * dataSet.FrameToMin;
end

% =====================================================================
% Smoothing + bootstrap helpers
% =====================================================================

function f = fitCurve(x, y, span, gridN)
%FITCURVE  LOWESS (tricube local-linear) on a grid spanning the data's own x range.
    ok = isfinite(x) & isfinite(y); x = x(ok); y = y(ok);
    f = struct("grid", [], "yhat", []);
    n = numel(x);
    if n < 5 || max(x) <= min(x), f.grid = [0 1]; f.yhat = [NaN NaN]; return; end
    g = linspace(min(x), max(x), gridN);
    k = max(5, round(span*n));
    yh = nan(1, gridN);
    for i = 1:gridN
        [~, idx] = mink(abs(x - g(i)), k);
        xd = x(idx); yd = y(idx);
        dmax = max(abs(xd - g(i)));
        if dmax <= 0, yh(i) = mean(yd); continue; end
        w = (1 - (abs(xd - g(i))/dmax).^3).^3;
        sw = sum(w); mx = sum(w.*xd)/sw; my = sum(w.*yd)/sw;
        sxx = sum(w.*(xd-mx).^2);
        if sxx <= eps, yh(i) = my; else, yh(i) = my + sum(w.*(xd-mx).*(yd-my))/sxx * (g(i)-mx); end
    end
    f.grid = g; f.yhat = yh;
end

function [v, clamped] = evalCurve(f, xq)
%EVALCURVE  Linear interpolation of a fitted curve; queries outside its range are
%   clamped to the nearest edge (flag returned).
    xq = xq(:).';                                   % output is always a row
    clamped = (xq < f.grid(1) | xq > f.grid(end)).';
    xc = min(max(xq, f.grid(1)), f.grid(end));
    v = interp1(f.grid, f.yhat, xc, "linear");
end

function rows = clusterRows(ids, mask)
%CLUSTERROWS  Row indices grouped by droplet, for the rows in mask.
    idx = find(mask);
    [~, ~, g] = unique(ids(idx));
    rows = accumarray(g, idx, [], @(r) {r});
end

function r = drawRows(rows)
%DRAWROWS  One cluster-bootstrap draw: droplets with replacement -> their rows.
    pick = randi(numel(rows), numel(rows), 1);
    r = vertcat(rows{pick});
end
