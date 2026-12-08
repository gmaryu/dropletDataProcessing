function out = compareNucleusFreePeriod(dataSets, setNames, contrasts, opts)
%COMPARENUCLEUSFREEPERIOD  Time-matched period differences between NUCLEUS-FREE
% droplet sets (e.g. sperm-free extract vs Nuc(-) droplets of the sperm-added
% extract, each +/- drug).
%
% Purpose: separate effects that cannot come from a nucleus. With sperm-free extract
% ("noSperm", no DNA anywhere) and Nuc(-) droplets of the sperm-added extract
% ("Nuc-", no nucleus in the droplet but the extract saw sperm before encapsulation):
%   drug(noSperm)  - ctrl(noSperm)  : drug effect with no DNA at all
%   drug(Nuc-)     - ctrl(Nuc-)     : = component A of decomposeChk1NuclearPeriod
%   Nuc- - noSperm (per arm)        : effect of having added sperm to the extract
% A replication-stress drug (e.g. aphidicolin, which only acts on replicating DNA)
% should show ~0 in the first contrast; a nonzero value is an off-target effect.
%
% Each contrast is the difference of mean period at MATCHED cycle start time: bins
% are quantiles of the two sets' pooled start times within their common support
% (opts.supportPct of each), per-bin mean differences are averaged with pooled-count
% weights. CIs from a droplet-cluster bootstrap (droplets resampled within each set).
% Period = (END_FRAME - START_FRAME) * FrameToMin, not-IGNORED cycles/droplets only
% (the same definition as decomposeChk1NuclearPeriod).
%
% INPUTS
%   dataSets  : 1xS cell of dataSet structs (.cycle START/END_FRAME, .info, .FrameToMin).
%   setNames  : 1xS string labels.
%   contrasts : Kx2 string array of [setA setB] -> estimate A - B.
%   opts (name-value)
%     .nBoot      : default 1000
%     .nTimeBins  : default 4
%     .supportPct : default [2.5 97.5]
%     .minPerBin  : min cycles per set per bin. default 10
%
% OUTPUT struct
%   .cycles    : per-cycle table (Set, DropletID, StartTime, Period)
%   .contrasts : table (Contrast, A, B, Estimate, CILo, CIHi, P, tLo, tHi, nA, nB)
%   .opts

arguments
    dataSets cell
    setNames string
    contrasts string
    opts.nBoot (1,1) double = 1000
    opts.nTimeBins (1,1) double = 4
    opts.supportPct (1,2) double = [2.5 97.5]
    opts.minPerBin (1,1) double = 10
end
assert(numel(dataSets)==numel(setNames), "dataSets and setNames must align.");
assert(size(contrasts,2)==2 && all(ismember(contrasts(:), setNames)), ...
    "contrasts must be Kx2 names drawn from setNames.");

parts = cell(numel(dataSets),1);
for i = 1:numel(dataSets)
    c = cycleTable(dataSets{i});
    parts{i} = table(repmat(setNames(i), height(c), 1), setNames(i) + "_" + string(c.POS_ID) + "_" + string(c.TRACK_ID), ...
        c.StartTime, c.Period, 'VariableNames', ["Set","DropletID","StartTime","Period"]);
end
T = vertcat(parts{:});
T = T(isfinite(T.StartTime) & isfinite(T.Period) & T.Period > 0, :);
out.cycles = T; out.opts = opts;

rng(51, "twister");
K = size(contrasts,1);
est = nan(K,1); lo = nan(K,1); hi = nan(K,1); p = nan(K,1);
tLo = nan(K,1); tHi = nan(K,1); nA = zeros(K,1); nB = zeros(K,1);
for k = 1:K
    mA = T.Set==contrasts(k,1); mB = T.Set==contrasts(k,2);
    ta = T.StartTime(mA); tb = T.StartTime(mB);
    lo_t = max(prctile(ta, opts.supportPct(1)), prctile(tb, opts.supportPct(1)));
    hi_t = min(prctile(ta, opts.supportPct(2)), prctile(tb, opts.supportPct(2)));
    if ~(hi_t > lo_t), continue; end
    tp = [ta; tb]; tp = tp(tp>=lo_t & tp<=hi_t);
    edges = prctile(tp, linspace(0,100,opts.nTimeBins+1)); edges(1) = lo_t; edges(end) = hi_t;
    A = T(mA,:); B = T(mB,:);
    est(k) = matchedDiff(A, B, edges, opts.minPerBin);
    rA = clusterRows(A.DropletID); rB = clusterRows(B.DropletID);
    bs = nan(opts.nBoot,1);
    for b = 1:opts.nBoot
        bs(b) = matchedDiff(A(drawRows(rA),:), B(drawRows(rB),:), edges, opts.minPerBin);
    end
    bs = bs(isfinite(bs));
    if ~isempty(bs)
        ci = prctile(bs, [2.5 97.5]); lo(k) = ci(1); hi(k) = ci(2);
        p(k) = min(max(2*min(mean(bs<=0), mean(bs>=0)), 1/(numel(bs)+1)), 1);
    end
    tLo(k) = lo_t; tHi(k) = hi_t;
    nA(k) = nnz(A.StartTime>=lo_t & A.StartTime<=hi_t); nB(k) = nnz(B.StartTime>=lo_t & B.StartTime<=hi_t);
end
out.contrasts = table(contrasts(:,1)+" - "+contrasts(:,2), contrasts(:,1), contrasts(:,2), est, lo, hi, p, ...
    tLo, tHi, nA, nB, 'VariableNames', ["Contrast","A","B","Estimate","CILo","CIHi","P","tLo","tHi","nA","nB"]);

fprintf("== compareNucleusFreePeriod: time-matched period differences (min) ==\n");
disp(out.contrasts);
end

% =====================================================================
function d = matchedDiff(A, B, edges, minPer)
    nb = numel(edges)-1; dk = nan(nb,1); w = zeros(nb,1);
    for k = 1:nb
        ia = A.StartTime >= edges(k) & (A.StartTime < edges(k+1) | (k==nb & A.StartTime <= edges(k+1)));
        ib = B.StartTime >= edges(k) & (B.StartTime < edges(k+1) | (k==nb & B.StartTime <= edges(k+1)));
        if nnz(ia) < minPer || nnz(ib) < minPer, continue; end
        dk(k) = mean(A.Period(ia)) - mean(B.Period(ib));
        w(k) = nnz(ia) + nnz(ib);
    end
    v = isfinite(dk);
    if ~any(v), d = NaN; else, d = sum(dk(v).*w(v)) / sum(w(v)); end
end

function c = cycleTable(dataSet)
    c = dataSet.cycle;
    cvn = string(c.Properties.VariableNames);
    if ismember("IGNORED", cvn), c = c(c.IGNORED == 0, :); end
    if isfield(dataSet, "info") && ismember("IGNORED", string(dataSet.info.Properties.VariableNames))
        okD = dataSet.info(dataSet.info.IGNORED == 0, :);
        keep = ismember(string(c.POS_ID)+"_"+string(c.TRACK_ID), string(okD.POS_ID)+"_"+string(okD.TRACK_ID));
        c = c(keep, :);
    end
    c.StartTime = double(c.START_FRAME) * dataSet.FrameToMin;
    c.Period    = double(c.END_FRAME - c.START_FRAME) * dataSet.FrameToMin;
end

function rows = clusterRows(ids)
    [~, ~, g] = unique(ids);
    rows = accumarray(g, (1:numel(ids)).', [], @(r) {r});
end

function r = drawRows(rows)
    r = vertcat(rows{randi(numel(rows), numel(rows), 1)});
end
