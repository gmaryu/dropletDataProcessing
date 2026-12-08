function out = analyzePhaseWaveform(nucDatas, nucTs, nucDataSets, condNames, opts)
%ANALYZEPHASEWAVEFORM  Period and cycle-phase waveform of nuclear vs cytoplasmic Cdk1
% in one Cdk1 phase class (default Phase 3), high-Chk1 arm vs low-Chk1 arm.
%
% Question: is the low interphase nuclear Cdk1 activity of Phase 3 cycles held down by
% Chk1? Cycles of the two arms have very different lengths, so each cycle is mapped
% from time to cycle phase phi = (frame - Peak1Frame) / (Peak2Frame - Peak1Frame)
% (0 = Cdk1 peak, 1 = next peak) and resampled on a common grid. With
% opts.align = "nucleus" the axis is instead the life of the nucleus,
%   tau = (frame - maskOn) / (NEB - maskOn)
% maskOn = first frame after Peak1 with a nuclear mask (nucVol > 0 on two consecutive
% frames), NEB = last frame with a mask up to InterphaseEndFrame. This removes mitotic
% exit, whose fixed duration takes a different share of a peak-to-peak cycle when the
% periods differ, and keeps only frames where the nuclear signal comes from a real
% mask (the nuclear ratio outside the mask is set to NaN). Activity is
% normalised per cycle to the cytoplasmic trace of that cycle,
%   act = (ratio - cytoMin) / (cytoPeak - cytoMin)        0 = cyto minimum, 1 = cyto peak
% for both the nuclear (nucMean_RATIO) and the cytoplasmic (cytMean_RATIO) signal, so
% D(phi) = nucleus - cytoplasm is in units of the cycle's cytoplasmic amplitude.
% Per cycle:
%   Period   : (Peak2Frame - Peak1Frame) * FrameToMin                       (min)
%   dLate    : mean D over opts.lateWindow  (late interphase)
%   dEarly   : mean D over opts.earlyWindow (early interphase)
%   nucLate  : mean nuclear activity over opts.lateWindow
%   crossPhi : first phi >= opts.crossFrom where D > 0 (nucleus overtakes cytoplasm)
%   PeakToMask : Peak1 -> maskOn (min), mitotic exit until the nucleus re-forms
%   NucDur     : maskOn -> NEB (min), lifetime of the nucleus
% Arm contrast = median(high) - median(low), droplet-cluster bootstrap CI/p; repeated
% on the cycles inside the start-N/C range shared by both arms ("ncMatched").
% Caveat: nuclear and cytoplasmic FRET ratios carry a compartment offset that is not
% activity; it is common to both arms, so read the ARM DIFFERENCE of D, not its sign.
%
% INPUTS
%   nucDatas    : 1x2 cell of loadPostprocessedBatch .nucData (nucMean_RATIO, cytMean_RATIO)
%   nucTs       : 1x2 cell of extractShapeFeatures tables with a PhasePred column
%   nucDataSets : 1x2 cell of dataSet structs (.FrameToMin)
%   condNames   : 1x2 string; opts.controlName = the HIGH-Chk1 arm
%   opts (name-value)
%     .controlName : default condNames(1)
%     .phase       : Cdk1 phase class analysed. default 3
%     .align       : "peak2peak" (default) | "nucleus" (mask onset -> NEB)
%     .nGrid       : phase grid points. default 101
%     .lateWindow  : default [0.6 0.9]
%     .earlyWindow : default [0.2 0.5]
%     .crossFrom   : default 0.3
%     .nBoot       : default 2000
%
% OUTPUT struct
%   .cycles  : per-cycle table (Condition, DropletID, CycleInDroplet, StartTime, logNC0,
%              Period, PeakToMask, NucDur, dLate, dEarly, nucLate, crossPhi, nebPhi,
%              intStartPhi (Cdk1 trough on the chosen axis), InNCoverlap)
%   .effects : table (Quantity, Subset, Gap_highMinusLow, CILo, CIHi, P, NHigh, NLow,
%              MedHigh, MedLow)
%   .wave    : struct per arm: phi, nuc/cyto/diff (cycles x nGrid), medians, quartiles,
%              diffCI (bootstrap 95% of the median D), nebPhi, intStartPhi, n, nDroplets
%   .diffGap : phi, gap (high - low median D), ci (2 x nGrid)
%   .opts

arguments
    nucDatas    cell
    nucTs       cell
    nucDataSets cell
    condNames   string
    opts.controlName string = ""
    opts.phase (1,1) double = 3
    opts.align (1,1) string {mustBeMember(opts.align, ["peak2peak","nucleus"])} = "peak2peak"
    opts.nGrid (1,1) double = 101
    opts.lateWindow (1,2) double = [0.6 0.9]
    opts.earlyWindow (1,2) double = [0.2 0.5]
    opts.crossFrom (1,1) double = 0.3
    opts.nBoot (1,1) double = 2000
end
assert(numel(condNames)==2, "analyzePhaseWaveform: two conditions required.");
if strlength(opts.controlName)==0, opts.controlName = condNames(1); end
hi = opts.controlName; lo = condNames(condNames~=hi);
phi = linspace(0, 1, opts.nGrid);

parts = cell(2,1); W = cell(2,1);
for a = 1:2
    [parts{a}, W{a}] = armCycles(nucDatas{a}, nucTs{a}, nucDataSets{a}, condNames(a), phi, opts);
end
T = vertcat(parts{:}); D = vertcat(W{1}.diff, W{2}.diff);
isHi = T.Condition==hi; isLo = T.Condition==lo;

% start-N/C range shared by both arms (5-95th percentile of each)
rng5 = @(m) prctile(T.logNC0(m), [5 95]);
rh = rng5(isHi); rl = rng5(isLo);
T.InNCoverlap = T.logNC0 >= max(rh(1), rl(1)) & T.logNC0 <= min(rh(2), rl(2));

qs = ["Period","PeakToMask","NucDur","dLate","dEarly","nucLate","crossPhi"];
subsets = ["all","ncMatched"]; masks = {true(height(T),1), T.InNCoverlap};
nQ = numel(qs); nS = numel(subsets);
est = nan(nS, nQ);
for s = 1:nS, est(s,:) = medianGaps(T(masks{s},:), qs, hi, lo); end
gap0 = median(D(isHi,:), 1, "omitnan") - median(D(isLo,:), 1, "omitnan");

rng(73, "twister");
rH = clusterRows(T.DropletID, isHi); rL = clusterRows(T.DropletID, isLo);
bs = nan(opts.nBoot, nS, nQ); bH = nan(opts.nBoot, opts.nGrid); bL = bH;
for b = 1:opts.nBoot
    iH = drawRows(rH); iL = drawRows(rL); idx = [iH; iL];
    for s = 1:nS, bs(b,s,:) = medianGaps(T(idx(masks{s}(idx)),:), qs, hi, lo); end
    bH(b,:) = median(D(iH,:), 1, "omitnan"); bL(b,:) = median(D(iL,:), 1, "omitnan");
end

rows = cell(nS*nQ, 1); k = 0;
for s = 1:nS
    Ts = T(masks{s},:);
    for j = 1:nQ
        k = k + 1; v = bs(:,s,j); ci = prctile(v, [2.5 97.5]);
        yh = Ts.(qs(j))(Ts.Condition==hi); yl = Ts.(qs(j))(Ts.Condition==lo);
        rows{k} = table(qs(j), subsets(s), est(s,j), ci(1), ci(2), bootP(v), nnz(isfinite(yh)), nnz(isfinite(yl)), ...
            median(yh,"omitnan"), median(yl,"omitnan"), 'VariableNames', ...
            ["Quantity","Subset","Gap_highMinusLow","CILo","CIHi","P","NHigh","NLow","MedHigh","MedLow"]);
    end
end
out.effects = vertcat(rows{:});

W{condNames==hi}.diffCI = prctile(bH, [2.5 97.5], 1);
W{condNames==lo}.diffCI = prctile(bL, [2.5 97.5], 1);
out.cycles = T;
out.wave = struct();
for a = 1:2, out.wave.(matlab.lang.makeValidName(condNames(a))) = W{a}; end
out.diffGap = struct("phi", phi, "gap", gap0, "ci", prctile(bH - bL, [2.5 97.5], 1));
out.opts = opts;

fprintf("== analyzePhaseWaveform (Phase %d, align = %s; high-Chk1 arm = '%s' vs '%s') ==\n", opts.phase, opts.align, hi, lo);
fprintf("   cycles: %s=%d (%d droplets)  %s=%d (%d droplets); N/C-overlap subset: %d / %d\n", ...
    hi, nnz(isHi), numel(rH), lo, nnz(isLo), numel(rL), nnz(isHi & T.InNCoverlap), nnz(isLo & T.InNCoverlap));
disp(out.effects);
end

% =====================================================================
function [G, w] = armCycles(nucData, T, dataSet, condName, phi, opts)
    dtm = dataSet.FrameToMin;
    nu = nucData.nucMean_RATIO; cy = nucData.cytMean_RATIO; nv = nucData.nucVol; nT = size(cy, 2);
    assert(ismember("PhasePred", string(T.Properties.VariableNames)), ...
        "analyzePhaseWaveform: table for '%s' has no PhasePred column.", condName);
    keep = T.PhasePred==opts.phase & isfinite(T.TraceRow) & isfinite(T.Peak1Frame) & isfinite(T.Peak2Frame);
    if ismember("IsValidCycle", string(T.Properties.VariableNames)), keep = keep & T.IsValidCycle; end
    T = T(keep, :); n = height(T); nG = numel(phi);
    N = nan(n, nG); C = N; nebPhi = nan(n,1); i0Phi = nebPhi; per = nebPhi; p2m = nebPhi; nucDur = nebPhi;
    for c = 1:n
        row = round(T.TraceRow(c)); f1 = round(T.Peak1Frame(c)); f2 = min(nT, round(T.Peak2Frame(c)));
        if f2 - f1 < 4, continue; end
        fr = f1:f2;
        cyc = cy(row, fr); cMin = min(cyc, [], "omitnan"); a = max(cyc, [], "omitnan") - cMin;
        if ~(isfinite(a) && a > 0), continue; end
        % life of the nucleus inside this cycle: mask onset -> last masked frame (NEB)
        fE = round(T.InterphaseEndFrame(c)); fOn = NaN; fOff = NaN;
        if isfinite(fE)
            has = nv(row, f1:min(fE, f2)) > 0;
            k = find(has(1:end-1) & has(2:end), 1);
            if ~isempty(k), fOn = f1 + k - 1; fOff = f1 + find(has, 1, "last") - 1; end
        end
        p2m(c) = (fOn - f1) * dtm; nucDur(c) = (fOff - fOn) * dtm;
        nuc = nu(row, fr);
        if opts.align == "nucleus"
            if ~(fOff - fOn >= 4), continue; end
            fA = fOn; fB = fOff; nuc(~(nv(row, fr) > 0)) = NaN;
        else
            fA = f1; fB = f2;
        end
        x = (fr - fA) / (fB - fA);
        C(c,:) = (interp1(x, cyc, phi) - cMin) / a;
        N(c,:) = (interp1(x, nuc, phi) - cMin) / a;
        per(c) = (f2 - f1) * dtm;
        nebPhi(c) = (T.InterphaseEndFrame(c) - fA) / (fB - fA);
        i0Phi(c)  = (T.InterphaseStartFrame(c) - fA) / (fB - fA);
    end
    D = N - C;
    inW = @(win) phi >= win(1) & phi <= win(2);
    dLate = mean(D(:, inW(opts.lateWindow)), 2, "omitnan");
    dEarly = mean(D(:, inW(opts.earlyWindow)), 2, "omitnan");
    nucLate = mean(N(:, inW(opts.lateWindow)), 2, "omitnan");
    crossPhi = nan(n,1); from = find(phi >= opts.crossFrom, 1);
    for c = 1:n
        j = find(D(c, from:end) > 0, 1);
        if ~isempty(j), crossPhi(c) = phi(from + j - 1); end
    end
    nc0 = double(T.StartNCvolRatio); lnc = nan(n,1); lnc(nc0 > 0) = log10(nc0(nc0 > 0));
    G = table(repmat(string(condName), n, 1), string(T.DropletID), double(T.CycleInDroplet), ...
        double(T.Peak1Frame) * dtm, lnc, per, p2m, nucDur, dLate, dEarly, nucLate, crossPhi, nebPhi, i0Phi, ...
        'VariableNames', ["Condition","DropletID","CycleInDroplet","StartTime","logNC0", ...
        "Period","PeakToMask","NucDur","dLate","dEarly","nucLate","crossPhi","nebPhi","intStartPhi"]);
    q = @(X, p) prctile(X, p, 1);
    w = struct("phi", phi, "nuc", N, "cyto", C, "diff", D, ...
        "nucMed", median(N, 1, "omitnan"), "nucQ25", q(N,25), "nucQ75", q(N,75), ...
        "cytoMed", median(C, 1, "omitnan"), "cytoQ25", q(C,25), "cytoQ75", q(C,75), ...
        "diffMed", median(D, 1, "omitnan"), "diffCI", nan(2, nG), ...
        "nucCoverage", mean(isfinite(N), 1), ...
        "nebPhi", median(nebPhi, "omitnan"), "intStartPhi", median(i0Phi, "omitnan"), ...
        "n", nnz(isfinite(C(:,1))), "nDroplets", numel(unique(G.DropletID(isfinite(C(:,1))))));
end

function g = medianGaps(T, qs, hi, lo)
    g = nan(1, numel(qs)); mh = T.Condition==hi; ml = T.Condition==lo;
    for j = 1:numel(qs)
        g(j) = median(T.(qs(j))(mh), "omitnan") - median(T.(qs(j))(ml), "omitnan");
    end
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
