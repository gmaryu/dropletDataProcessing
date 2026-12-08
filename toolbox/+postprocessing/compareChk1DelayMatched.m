function out = compareChk1DelayMatched(cycles, condNames, opts)
%COMPAREHK1DELAYMATCHED  Geometry-corrected version of the Chk1 replication-delay
% interaction (postprocessing.compareChk1Delay), to defuse the selection bias that
% the Chk1 inhibitor itself changes WHAT replicates.
%
% THE BIAS being corrected: the inhibitor raises the ON nuclear-volume threshold
% (~2x) and lowers the P2 fraction, so the "replication-active" cells are a
% treatment-SELECTED subset — the inhibitor's active cells include large nuclei
% that in control would be arrested, not replicating. A raw control-vs-inhibitor
% period gap in the active group therefore partly compares different geometries,
% not the same cells with/without Chk1. This function removes that by comparing
% only geometry-comparable cells.
%
% THREE interaction estimates on the SAME Condition x replication-state design
% (positive = control is EXTRA-long specifically when replicating):
%   raw       : no geometry handling, all cells (reproduces compareChk1Delay).
%   adjusted  : cells restricted to the per-group nuclear-volume COMMON SUPPORT
%               (the overlap of the two arms' volume ranges — no extrapolation
%               across the treatment-shifted threshold), with log10(nuclear volume)
%               and N/C ratio added as covariates. This is the primary corrected
%               estimate.
%   matched   : nearest-neighbour caliper matching of control<->inhibitor cells on
%               standardized log10(nuclear volume) WITHIN each group, then the
%               matched period gap per group; interaction = gap_active - gap_pre.
%               A model-free robustness check on the adjusted estimate.
% All three carry a droplet-cluster bootstrap CI + two-sided p. Geometry BALANCE is
% reported as the standardized mean difference (SMD) of log10(nuclear volume)
% between arms, before vs after the common-support restriction.
%
% INPUT
%   cycles    : the per-cycle table from compareChk1Delay (.cycles) — needs
%               Condition, Group ("active"/"pre"), DropletID, StartTime, Period,
%               NucVol, NCratio.
%   condNames : condition labels (control first is conventional).
%   opts (name-value)
%     .controlName  : the (delayed) control arm. default condNames(1)
%     .nBoot        : droplet-cluster bootstrap resamples. default 2000
%     .adjustStart  : include cycle start time as a covariate. default true
%     .supportPct   : [lo hi] percentiles defining each arm's volume range for the
%                     common-support overlap. default [2.5 97.5]
%     .caliper      : NN match max distance in SD of standardized log10 volume.
%                     default 0.2
%
% OUTPUT struct
%   .estimates : table (Method, Interaction, CILo, CIHi, P, N) for raw/adjusted/matched.
%   .balance   : table (Group, SMD_before, SMD_after, n_before, n_after) — log10 vol.
%   .support   : per-group common-support window [lo hi] in natural nuclear volume.
%   .cyclesCS  : the common-support-restricted cycle table used by adjusted/matched.
%   .opts      : resolved options.

arguments
    cycles table
    condNames string
    opts.controlName string = ""
    opts.nBoot (1,1) double = 2000
    opts.adjustStart (1,1) logical = true
    opts.supportPct (1,2) double = [2.5 97.5]
    opts.caliper (1,1) double = 0.2
end
if strlength(opts.controlName)==0, opts.controlName = condNames(1); end
req = ["Condition","Group","DropletID","StartTime","Period","NucVol","NCratio"];
assert(all(ismember(req, string(cycles.Properties.VariableNames))), ...
    "compareChk1DelayMatched: cycles missing required columns (%s).", strjoin(req,", "));

G = cycles(isfinite(cycles.Period) & isfinite(cycles.StartTime) & cycles.NucVol>0, :);
G.logVol = log10(G.NucVol);
groups = ["active","pre"];

% ---- common support per group + balance -------------------------------------
csMask = false(height(G),1);
support = table(strings(2,1), nan(2,1), nan(2,1), 'VariableNames', {'Group','volLo','volHi'});
balGroup = strings(2,1); smdBefore=nan(2,1); smdAfter=nan(2,1); nBefore=zeros(2,1); nAfter=zeros(2,1);
for k = 1:2
    inG = G.Group==groups(k);
    vc = G.logVol(inG & G.Condition==opts.controlName);
    vi = G.logVol(inG & G.Condition~=opts.controlName);
    balGroup(k) = groups(k); nBefore(k) = nnz(inG);
    smdBefore(k) = smd(vc, vi);
    if isempty(vc) || isempty(vi)
        support.Group(k)=groups(k); continue;
    end
    lo = max(prctile(vc,opts.supportPct(1)), prctile(vi,opts.supportPct(1)));
    hi = min(prctile(vc,opts.supportPct(2)), prctile(vi,opts.supportPct(2)));
    inWin = inG & G.logVol>=lo & G.logVol<=hi;
    csMask = csMask | inWin;
    support.Group(k)=groups(k); support.volLo(k)=10^lo; support.volHi(k)=10^hi;
    nAfter(k) = nnz(inWin);
    smdAfter(k) = smd(G.logVol(inWin & G.Condition==opts.controlName), ...
                      G.logVol(inWin & G.Condition~=opts.controlName));
end
out.support = support;
out.balance = table(balGroup, smdBefore, smdAfter, nBefore, nAfter, ...
    'VariableNames', {'Group','SMD_before','SMD_after','n_before','n_after'});
Gcs = G(csMask,:);
out.cyclesCS = Gcs;

% ---- standardized matching variable (pooled log10 volume) -------------------
mu = mean(G.logVol); sd = std(G.logVol);
G.Z   = (G.logVol - mu)/sd;
Gcs.Z = (Gcs.logVol - mu)/sd;

% ---- three interaction estimates (each droplet-cluster bootstrapped) ---------
rng(11,"twister");
[rawEst,  rawCI,  rawP,  rawN ] = bootInteraction(G,  condNames, opts, false, @fitAdjusted);
[adjEst,  adjCI,  adjP,  adjN ] = bootInteraction(Gcs, condNames, opts, true,  @fitAdjusted);
[matEst,  matCI,  matP,  matN ] = bootInteraction(Gcs, condNames, opts, true,  @(T,cn,o) fitMatched(T,cn,o));

Method = ["raw"; "adjusted"; "matched"];
Interaction = [rawEst; adjEst; matEst];
CILo = [rawCI(1); adjCI(1); matCI(1)];
CIHi = [rawCI(2); adjCI(2); matCI(2)];
P    = [rawP; adjP; matP];
N    = [rawN; adjN; matN];
out.estimates = table(Method, Interaction, CILo, CIHi, P, N);
out.opts = opts;

% ---- report -----------------------------------------------------------------
fprintf("== compareChk1DelayMatched: geometry-corrected interaction (control='%s') ==\n", opts.controlName);
fprintf("   nuclear-volume balance (SMD of log10 vol, |SMD|<0.1 = well balanced):\n");
disp(out.balance);
fprintf("   common-support window (natural nuclear volume, um^3):\n");
disp(out.support);
fprintf("   interaction estimates (min; + = control extra-long when replicating):\n");
disp(out.estimates);
end

% =====================================================================
% Local helpers
% =====================================================================

function bi = fitAdjusted(T, controlName, opts)
%FITADJUSTED  OLS interaction coef; with geometry covariates when opts.useGeom.
    ic = double(T.Condition==controlName);
    ia = double(T.Group=="active");
    X  = [ones(height(T),1), ic, ia, ic.*ia];
    if opts.adjustStart, X = [X, T.StartTime]; end
    if opts.useGeom,     X = [X, T.logVol, T.NCratio]; end
    if rank(X) < size(X,2), bi = NaN; return; end
    b  = X \ T.Period;
    bi = b(4);
end

function bi = fitMatched(T, controlName, opts)
%FITMATCHED  Matched interaction = matched gap(active) - matched gap(pre), via
%   1-NN caliper matching of control->non-control on standardized log10 volume.
    gA = matchedGap(T(T.Group=="active",:), controlName, opts.caliper);
    gP = matchedGap(T(T.Group=="pre",:),    controlName, opts.caliper);
    bi = gA - gP;
end

function g = matchedGap(Tg, controlName, caliper)
%MATCHEDGAP  Mean control-minus-matched-noncontrol period within one group.
    if isempty(Tg), g = NaN; return; end
    ctrl = Tg(Tg.Condition==controlName, :);
    inh  = Tg(Tg.Condition~=controlName, :);
    if isempty(ctrl) || isempty(inh), g = NaN; return; end
    gaps = nan(height(ctrl),1);
    for i = 1:height(ctrl)
        [d, j] = min(abs(inh.Z - ctrl.Z(i)));
        if d <= caliper, gaps(i) = ctrl.Period(i) - inh.Period(j); end
    end
    g = mean(gaps, "omitnan");
end

function [est, ci, p, n] = bootInteraction(G, condNames, opts, useGeom, fitFun)
%BOOTINTERACTION  Point estimate + droplet-cluster bootstrap CI/p for an
%   interaction fit function. Droplets resampled with replacement, stratified by
%   condition so both arms are always present.
    o = opts; o.useGeom = useGeom;
    est = fitFun(G, opts.controlName, o);
    n = height(G);
    C = numel(condNames);
    uidByCond = cell(C,1);
    for i = 1:C, uidByCond{i} = unique(G.DropletID(G.Condition==condNames(i))); end
    b = nan(opts.nBoot,1);
    for it = 1:opts.nBoot
        pick = strings(0,1);
        for i = 1:C
            u = uidByCond{i};
            if isempty(u), continue; end
            pick = [pick; u(randi(numel(u), numel(u), 1))]; %#ok<AGROW>
        end
        idx = expandByDraw(G.DropletID, pick);
        if isempty(idx), continue; end
        b(it) = fitFun(G(idx,:), opts.controlName, o);
    end
    b = b(isfinite(b));
    if isempty(b), ci = [NaN NaN]; p = NaN; return; end
    ci = prctile(b, [2.5 97.5]);
    p  = 2*min(mean(b<=0), mean(b>=0));
    p  = min(max(p, 1/(numel(b)+1)), 1);
end

function idx = expandByDraw(dropletID, drawnIDs)
%EXPANDBYDRAW  Row indices so each drawn droplet contributes its rows once per draw.
    [uDraw,~,ic] = unique(drawnIDs);
    cnt = accumarray(ic,1);
    idx = [];
    for j = 1:numel(uDraw)
        rows = find(dropletID == uDraw(j));
        if isempty(rows), continue; end
        idx = [idx; repmat(rows, cnt(j), 1)]; %#ok<AGROW>
    end
end

function d = smd(a, b)
%SMD  Standardized mean difference (Cohen-style, pooled SD). NaN if undefined.
    a = a(isfinite(a)); b = b(isfinite(b));
    if numel(a)<2 || numel(b)<2, d = NaN; return; end
    sp = sqrt((var(a)+var(b))/2);
    if sp==0, d = 0; else, d = (mean(a)-mean(b))/sp; end
end
