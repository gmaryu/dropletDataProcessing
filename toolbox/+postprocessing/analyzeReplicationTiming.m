function out = analyzeReplicationTiming(cycleTables, names, opts)
%ANALYZEREPLICATIONTIMING  Is P2's high DNA fold change just a longer cycle?
%
%   out = postprocessing.analyzeReplicationTiming({Jctrl, Jpert}, ["control","CHIR124"])
%
% DNA_FC_CYCLE (current / previous cycle Q90) accumulates over the whole cycle, so
% a phase with longer cycles (P2 = delayed Cdk1 activation) would show a higher
% fold change even at the same replication RATE. This separates the two readings:
%   * RATE   = log2(DNA_FC) / cycle duration x 60   (replication rounds per hour)
%   * ADJUST = OLS  log2FC ~ phase + log10(duration) [+ log10(nucVol)], per condition;
%              the P2-vs-P1 (and P3-vs-P1) coefficient is compared raw vs adjusted,
%              with a DROPLET-cluster bootstrap CI (cycles of one droplet are not
%              independent).
%
% Inputs
%   cycleTables : 1xK cell of joined per-cycle tables (plotDNAReplicationRelations
%                 .cycleTable) with an added numeric column `durCol` (minutes)
%   names       : 1xK string condition names
% Options
%   durCol   ("Duration")  cycle-duration column (minutes) used for the rate/adjustment
%   phases   ([1 2 3])
%   nBoot    (1000)
%
% Output struct
%   .byPhase   Condition Phase n DurMed DurQ25 DurQ75 Log2FCMed RateMed RateQ25 RateQ75
%   .tests     Condition Metric KWp pP2vsP1 pP2vsP3 pP1vsP3   (rank-sum, unadjusted)
%   .effects   Condition Contrast Model Coef CILo CIHi       (log2FC units, vs P1)
%   .cycles    the input tables with Log2FC / Rate columns added

arguments
    cycleTables (1,:) cell
    names (1,:) string
    opts.durCol (1,1) string = "Duration"
    opts.phases (1,:) double = [1 2 3]
    opts.nBoot (1,1) double = 1000
end

K = numel(cycleTables);
bp = {}; ts = {}; ef = {};
for c = 1:K
    J = cycleTables{c};
    J.Dur    = double(J.(char(opts.durCol)));
    ok = isfinite(J.DNA) & J.DNA > 0 & isfinite(J.Dur) & J.Dur > 0 & ismember(J.Phase, opts.phases);
    J = J(ok, :);
    J.Log2FC = log2(J.DNA);
    J.Rate   = J.Log2FC ./ J.Dur * 60;          % replication rounds per hour
    J.DropletID = string(J.DropletID);
    cycleTables{c} = J;

    for p = opts.phases
        m = J.Phase == p;
        bp(end+1,:) = {names(c), p, nnz(m), median(J.Dur(m)), prctile(J.Dur(m),25), prctile(J.Dur(m),75), ...
            median(J.Log2FC(m)), median(J.Rate(m)), prctile(J.Rate(m),25), prctile(J.Rate(m),75)}; %#ok<AGROW>
    end
    for metric = ["Dur","Log2FC","Rate"]
        v = J.(char(metric));
        kw = NaN; if numel(unique(J.Phase)) > 1, kw = kruskalwallis(v, J.Phase, "off"); end
        ts(end+1,:) = {names(c), metric, kw, rs(v, J.Phase, 2, 1), rs(v, J.Phase, 2, 3), rs(v, J.Phase, 1, 3)}; %#ok<AGROW>
    end

    % ---- phase effect on log2FC: raw vs duration-adjusted (vs +nucVol) ----
    models = ["raw", "+log dur", "+log dur +log vol"];
    for mi = 1:numel(models)
        [coef, names2] = phaseCoefs(J, mi, opts.phases);
        cb = clusterBoot(J, @(Jb) phaseCoefs(Jb, mi, opts.phases), opts.nBoot, numel(coef));
        for q = 1:numel(coef)
            ci = prctile(cb(:,q), [2.5 97.5]);
            ef(end+1,:) = {names(c), names2(q), models(mi), coef(q), ci(1), ci(2)}; %#ok<AGROW>
        end
    end
end
out.byPhase = cell2table(bp, "VariableNames", ...
    {'Condition','Phase','n','DurMed','DurQ25','DurQ75','Log2FCMed','RateMed','RateQ25','RateQ75'});
out.tests = cell2table(ts, "VariableNames", {'Condition','Metric','KWp','pP2vsP1','pP2vsP3','pP1vsP3'});
out.effects = cell2table(ef, "VariableNames", {'Condition','Contrast','Model','Coef','CILo','CIHi'});
out.cycles = cycleTables;
out.names = names;
end

% =====================================================================
function p = rs(v, ph, a, b)
    x = v(ph == a); y = v(ph == b);
    p = NaN; if numel(x) >= 3 && numel(y) >= 3, p = ranksum(x, y); end
end

function [coef, lbl] = phaseCoefs(J, model, phases)
% OLS with P1 as reference; returns the non-reference phase coefficients.
    others = phases(phases ~= 1);
    lbl = "P" + string(others) + "-P1";
    coef = nan(1, numel(others));
    X = zeros(height(J), numel(others));
    for k = 1:numel(others), X(:,k) = J.Phase == others(k); end
    if model >= 2, X = [X, log10(J.Dur)]; end
    if model >= 3
        lv = log10(J.NucVol); lv(~isfinite(lv)) = NaN;
        X = [X, lv];
    end
    ok = all(isfinite(X), 2) & isfinite(J.Log2FC);
    if nnz(ok) < size(X,2) + 3 || any(sum(X(ok,1:numel(others)),1) < 2), return; end
    b = [ones(nnz(ok),1) X(ok,:)] \ J.Log2FC(ok);
    coef = b(2:1+numel(others))';
end

function cb = clusterBoot(J, fn, nBoot, nOut)
    cb = nan(nBoot, nOut);
    [~, ~, gi] = unique(J.DropletID);
    rowsOf = accumarray(gi, (1:height(J))', [], @(r) {r});
    nD = numel(rowsOf);
    for k = 1:nBoot
        Jb = J(vertcat(rowsOf{randi(nD, nD, 1)}), :);
        cb(k,:) = fn(Jb);
    end
end
