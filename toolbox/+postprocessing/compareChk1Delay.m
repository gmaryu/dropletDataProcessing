function out = compareChk1Delay(preds, Ts, dataSets, condNames, opts)
%COMPAREHK1DELAY  Does Chk1 (Chk1-inhibitor-sensitive) checkpoint activity lengthen
% the cell cycle SPECIFICALLY in DNA-replication-active cycles?
%
% Hypothesis (single experiment, control vs Chk1 inhibitor arms of the same day):
% if the replication checkpoint — a Chk1-dependent signal — is what makes control
% cycles run long, then removing Chk1 (inhibitor) should SHORTEN the cycle mostly
% in cycles that are actively replicating, and much less in cycles that have not yet
% begun replication. The evidence is therefore a DIFFERENCE-IN-DIFFERENCES: the
% control-minus-inhibitor period gap should be LARGER in replication-active cycles
% than in pre-replication cycles (a Condition x ReplicationState interaction).
%
% Two cycle groups (defined from independent axes — see below):
%   "active" : DNA-replication-active AND in an early Cdk1 phase.
%              DNA_FC_CYCLE >= fcThreshold  &  PhasePred in opts.activePhases (default [1 2]).
%   "pre"    : pre-replication interphase — a Phase-1 cycle that has not replicated.
%              PhasePred == opts.prePhase (default 1)  &  DNA_FC_CYCLE < fcThreshold.
% The "pre" group is the internal NEGATIVE CONTROL: if the inhibitor shortened every
% cycle equally (a non-checkpoint effect) the interaction would be ~0.
%
% INDEPENDENCE / non-circularity: the Cdk1 PHASE label comes from the
% waveform-shape classifier (never sees period, N/C, volume or condition) and is
% applied WITHOUT refit to both arms; the replication call comes from the
% independent DNA fold change (dataSet.cycle.DNA_FC_CYCLE). Period and start time
% are geometry-free cell-cycle read-outs. So none of the grouping axes are the
% outcome (period) being tested.
%
% CAVEAT the caller must frame (this function does not correct for it): the Chk1
% inhibitor itself changes what replicates (it raises the ON nuclear-volume
% threshold ~2x and lowers the P2 fraction). The "active" cycles are therefore a
% treatment-SELECTED subset, so a raw interaction is suggestive, not a clean causal
% estimate. This is the deliberately-simple first-pass ("raw, two groups") analysis;
% a geometry-matched version is the natural follow-up.
%
% INPUTS
%   preds      : 1xC cell of applyPhaseClassifier tables (one per condition arm),
%                each with DropletID, CycleInDroplet, PhasePred.
%   Ts         : 1xC cell of extractShapeFeatures tables (Position, Droplet,
%                CycleInDroplet, DropletID + geometry), aligned with preds.
%   dataSets   : 1xC cell of dataSet structs; each .cycle has POS_ID/TRACK_ID/
%                CYCLE_ID, START_MINUTE, DURATION and DNA_FC_CYCLE
%                (run visualization.calcCycleAdditionalFeatures first if missing).
%   condNames  : 1xC string array of condition labels (e.g. ["control","inhibitor"]).
%   opts (name-value)
%     .controlName  : which condName is the (delayed) control. default condNames(1)
%     .phaseCol     : phase column in preds. default "PhasePred"
%     .fcThreshold  : replicating if DNA_FC_CYCLE >= this. default 1.3
%     .activePhases : phases allowed in the "active" group. default [1 2]
%     .prePhase     : phase of the pre-replication group. default 1
%     .nBoot        : droplet-cluster bootstrap resamples. default 2000
%     .adjustStart  : include cycle start time as a period covariate. default true
%
% OUTPUT struct
%   .cycles        : per-cycle table (Condition, DropletID, CycleInDroplet, Phase,
%                    DNA_FC, ReplActive, Group, StartTime, Period, NucVol, NCratio)
%                    restricted to the two groups.
%   .test          : the Condition x Group interaction on Period — coefficient (in
%                    minutes: the EXTRA control-minus-inhibitor gap in active vs pre
%                    cycles), bootstrap CI and two-sided p, plus the fitted model.
%   .groupContrast : per-group control-minus-inhibitor period gap (median & mean)
%                    with cluster-bootstrap CI and n.
%   .opts          : the resolved options.

arguments
    preds       cell
    Ts          cell
    dataSets    cell
    condNames   string
    opts.controlName  string  = ""
    opts.phaseCol (1,1) string = "PhasePred"
    opts.fcThreshold (1,1) double = 1.3
    opts.activePhases (1,:) double = [1 2]
    opts.prePhase (1,1) double = 1
    opts.nBoot (1,1) double = 2000
    opts.adjustStart (1,1) logical = true
end

C = numel(preds);
assert(numel(Ts)==C && numel(dataSets)==C && numel(condNames)==C, ...
    "preds, Ts, dataSets and condNames must have the same length.");
if strlength(opts.controlName)==0, opts.controlName = condNames(1); end
assert(any(condNames==opts.controlName), ...
    "controlName '%s' is not one of condNames (%s).", opts.controlName, strjoin(condNames,", "));

% ---- assemble the per-cycle table across arms ------------------------------
parts = cell(C,1);
for i = 1:C
    parts{i} = armTable(preds{i}, Ts{i}, dataSets{i}, condNames(i), opts);
end
G = vertcat(parts{:});

% ---- group membership -------------------------------------------------------
G.ReplActive = G.DNA_FC >= opts.fcThreshold;
grp = strings(height(G),1);
grp(G.ReplActive & ismember(G.Phase, opts.activePhases)) = "active";
grp(G.Phase==opts.prePhase & ~G.ReplActive)             = "pre";
G.Group = grp;

% keep only the two groups with finite period / start time
keep = ismember(G.Group, ["active","pre"]) & isfinite(G.Period) & isfinite(G.StartTime);
G = G(keep,:);
assert(~isempty(G), "compareChk1Delay: no cycles fell into the active/pre groups.");
out.cycles = G;
out.opts   = opts;

% ---- design for the interaction --------------------------------------------
% isControl = 1 for the control arm (so a POSITIVE Condition coef = control longer);
% isActive  = 1 for the replication-active group. The interaction isControl*isActive
% is the extra control-minus-inhibitor gap in active vs pre cycles (minutes).
isControl = double(G.Condition == opts.controlName);
isActive  = double(G.Group == "active");
y         = G.Period;
if opts.adjustStart
    Xbase = [isControl, isActive, isControl.*isActive, G.StartTime];
    coefNames = ["Intercept","Condition(control)","Group(active)","Interaction","StartTime"];
else
    Xbase = [isControl, isActive, isControl.*isActive];
    coefNames = ["Intercept","Condition(control)","Group(active)","Interaction"];
end
X = [ones(height(G),1), Xbase];
beta = X \ y;
interactionIdx = 4;                                   % column of isControl*isActive (+Intercept)

% ---- droplet-cluster bootstrap ---------------------------------------------
% Cycles from the same droplet are correlated, so resample DROPLETS (not cycles).
% Bootstrap is stratified within condition so both arms are always represented.
rng(7,"twister");
uidByCond = cell(C,1);
for i = 1:C
    uidByCond{i} = unique(G.DropletID(G.Condition==condNames(i)));
end
bInt = nan(opts.nBoot,1);
gapActive = nan(opts.nBoot,1);
gapPre    = nan(opts.nBoot,1);
for b = 1:opts.nBoot
    pick = strings(0,1);
    for i = 1:C
        u = uidByCond{i};
        if isempty(u), continue; end
        r = u(randi(numel(u), numel(u), 1));         % resample droplets with replacement
        pick = [pick; r];                             %#ok<AGROW>
    end
    % build the bootstrap row set (a droplet drawn k times contributes k copies)
    [tf, ~] = ismember(G.DropletID, pick);
    if ~any(tf), continue; end
    % expand duplicates: count how many times each drawn droplet appears
    idxRows = expandByDraw(G.DropletID, pick);
    Gb = G(idxRows,:);
    yb = Gb.Period;
    icb = double(Gb.Condition==opts.controlName);
    iab = double(Gb.Group=="active");
    if opts.adjustStart
        Xb = [ones(height(Gb),1), icb, iab, icb.*iab, Gb.StartTime];
    else
        Xb = [ones(height(Gb),1), icb, iab, icb.*iab];
    end
    if rank(Xb) < size(Xb,2), continue; end
    bb = Xb \ yb;
    bInt(b) = bb(interactionIdx);
    gapActive(b) = medianGap(Gb, opts.controlName, "active");
    gapPre(b)    = medianGap(Gb, opts.controlName, "pre");
end
bInt = bInt(isfinite(bInt));

test = struct();
test.coefNames        = coefNames;
test.beta             = beta;
test.interaction      = beta(interactionIdx);
test.interactionCI    = prctile(bInt, [2.5 97.5]);
test.interactionP     = bootP(bInt);
test.nBootUsed        = numel(bInt);
test.adjustStart      = opts.adjustStart;
out.test = test;

% ---- per-group control-minus-inhibitor gap (descriptive) -------------------
out.groupContrast = groupContrastTable(G, opts.controlName, condNames, ...
    gapActive(isfinite(gapActive)), gapPre(isfinite(gapPre)));

% ---- report -----------------------------------------------------------------
fprintf("== compareChk1Delay: control='%s' vs others; fcThr=%.2f ==\n", ...
    opts.controlName, opts.fcThreshold);
fprintf("   groups: active n=%d (repl. & phase %s), pre n=%d (phase %d, not repl.)\n", ...
    nnz(G.Group=="active"), mat2str(opts.activePhases), nnz(G.Group=="pre"), opts.prePhase);
disp(out.groupContrast);
fprintf("   INTERACTION (extra control-minus-inhibitor gap, active vs pre): %+.1f min", test.interaction);
fprintf("  95%%CI [%+.1f, %+.1f]  p=%.3g  (droplet bootstrap n=%d)\n", ...
    test.interactionCI(1), test.interactionCI(2), test.interactionP, test.nBootUsed);
if opts.adjustStart, fprintf("   (period adjusted for cycle start time)\n"); end
end

% =====================================================================
% Local helpers
% =====================================================================

function G = armTable(pred, T, dataSet, condName, opts)
%ARMTABLE  One condition arm -> per-cycle {Condition,keys,Phase,DNA_FC,StartTime,
%   Period,NucVol,NCratio}. Timing+DNA come from dataSet.cycle (keyed on
%   POS_ID/TRACK_ID/CYCLE_ID), phase from pred (keyed on DropletID+CycleInDroplet).
    tvn = string(T.Properties.VariableNames);
    need = ["Position","Droplet","CycleInDroplet","DropletID", ...
            "InterphaseNCvolRatioMean","InterphaseNucVolMean"];
    miss = need(~ismember(need, tvn));
    assert(isempty(miss), "%s: Ts missing column(s): %s", condName, strjoin(miss,", "));
    assert(isfield(dataSet,"cycle") && istable(dataSet.cycle), "%s: dataSet.cycle missing.", condName);

    c = dataSet.cycle;
    cvn = string(c.Properties.VariableNames);
    for req = ["START_MINUTE","DURATION","DNA_FC_CYCLE"]
        assert(ismember(req, cvn), ...
            "%s: dataSet.cycle has no '%s' (run calcCycleAdditionalFeatures).", condName, req);
    end
    cKey = string(c.POS_ID) + "_" + string(c.TRACK_ID) + "_" + string(c.CYCLE_ID);
    tKey = string(T.Position) + "_" + string(T.Droplet) + "_" + string(T.CycleInDroplet);
    [tf, loc] = ismember(tKey, cKey);
    n = height(T);
    startT = nan(n,1); period = nan(n,1); dna = nan(n,1);
    startT(tf) = c.START_MINUTE(loc(tf));
    period(tf) = c.DURATION(loc(tf));
    dna(tf)    = c.DNA_FC_CYCLE(loc(tf));

    base = table();
    base.Condition      = repmat(string(condName), n, 1);
    base.DropletID      = string(T.DropletID);
    base.CycleInDroplet = double(T.CycleInDroplet);
    base.StartTime      = startT;
    base.Period         = period;
    base.DNA_FC         = dna;
    base.NucVol         = double(T.InterphaseNucVolMean);
    base.NCratio        = double(T.InterphaseNCvolRatioMean);

    % attach phase from pred (valid classified cycles only)
    phaseCol = opts.phaseCol;
    pvn = string(pred.Properties.VariableNames);
    if ~ismember(phaseCol, pvn)
        alt = ["PhasePred","PhaseGMM","Phase"]; hit = alt(ismember(alt,pvn));
        assert(~isempty(hit), "%s: pred has no phase column.", condName);
        phaseCol = hit(1);
    end
    P = table(string(pred.DropletID), double(pred.CycleInDroplet), double(pred.(char(phaseCol))), ...
        'VariableNames', {'DropletID','CycleInDroplet','Phase'});
    G = innerjoin(base, P, "Keys", ["DropletID","CycleInDroplet"]);
end

function idx = expandByDraw(dropletID, drawnIDs)
%EXPANDBYDRAW  Row indices so each drawn droplet contributes its rows once per draw
%   (a droplet sampled k times in the bootstrap appears k times).
    [uDraw,~,ic] = unique(drawnIDs);
    cnt = accumarray(ic,1);                  % how many times each unique droplet drawn
    idx = [];
    for j = 1:numel(uDraw)
        rows = find(dropletID == uDraw(j));
        if isempty(rows), continue; end
        idx = [idx; repmat(rows, cnt(j), 1)]; %#ok<AGROW>
    end
end

function g = medianGap(G, controlName, grp)
%MEDIANGAP  control-minus-(pooled non-control) median period within one group.
    inGrp = G.Group == grp;
    dc = G.Period(inGrp & G.Condition==controlName);
    di = G.Period(inGrp & G.Condition~=controlName);
    if isempty(dc) || isempty(di), g = NaN; else, g = median(dc) - median(di); end
end

function p = bootP(b)
%BOOTP  Two-sided bootstrap p-value for "coefficient differs from 0".
    if isempty(b), p = NaN; return; end
    p = 2*min(mean(b<=0), mean(b>=0));
    p = min(max(p, 1/(numel(b)+1)), 1);      % floor at resolution, cap at 1
end

function Tc = groupContrastTable(G, controlName, condNames, gapActiveBoot, gapPreBoot)
%GROUPCONTRASTTABLE  Descriptive control-minus-inhibitor period gap per group.
    other = condNames(condNames~=controlName);
    otherLbl = strjoin(other, "+");
    grps = ["active","pre"];
    Group = strings(2,1); nCtrl = zeros(2,1); nOther = zeros(2,1);
    medCtrl = nan(2,1); medOther = nan(2,1); gapMed = nan(2,1);
    gapLo = nan(2,1); gapHi = nan(2,1);
    boot = {gapActiveBoot, gapPreBoot};
    for k = 1:2
        inG = G.Group==grps(k);
        dc = G.Period(inG & G.Condition==controlName);
        di = G.Period(inG & ismember(G.Condition, other));
        Group(k) = grps(k);
        nCtrl(k) = numel(dc); nOther(k) = numel(di);
        medCtrl(k) = median(dc); medOther(k) = median(di);
        gapMed(k)  = median(dc) - median(di);
        if ~isempty(boot{k})
            ci = prctile(boot{k}, [2.5 97.5]); gapLo(k)=ci(1); gapHi(k)=ci(2);
        end
    end
    vnames = ["Group", "n_"+controlName, "n_"+otherLbl, ...
              "med_"+controlName, "med_"+otherLbl, "gapMedian_min", "gapLo", "gapHi"];
    Tc = table(Group, nCtrl, nOther, medCtrl, medOther, gapMed, gapLo, gapHi, ...
        'VariableNames', vnames);
end
