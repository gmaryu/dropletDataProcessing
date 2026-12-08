function out = compareNuclearVolume(Ts, preds, dataSets, condNames, opts)
%COMPARENUCLEARVOLUME  Does the Chk1 inhibitor change interphase NUCLEAR VOLUME
% itself (control vs inhibitor), unconditional on replication?
%
% This is the confounder-vs-mediator probe behind postprocessing.compareChk1DelayMatched.
% There, adjusting for nuclear volume removed the replication-specific period delay.
% That is expected if nuclear volume is a CONFOUNDER (the inhibitor changes WHICH
% cells replicate, not their period) but would be over-adjustment if volume is a
% MEDIATOR (the inhibitor changes volume, which changes period). To tell them apart
% we must ask whether the inhibitor moves nuclear volume DIRECTLY.
%
% KEY DESIGN POINT — avoid the collider. The inhibitor affects replication, so
% comparing nuclear volume WITHIN "replication-active" cells conditions on a
% treatment-affected variable and would show a difference under pure selection. So
% the primary comparison here is UNCONDITIONAL (all cycles). Cdk1 PHASE is a
% waveform-shape label that never sees volume, so a within-phase breakdown is
% reported too, but the headline is the unconditional, start-time-adjusted contrast.
%
% Interpreting the result:
%   ratio ~ 1, not significant  -> inhibitor does NOT change nuclear volume
%       => volume is a CONFOUNDER; the compareChk1DelayMatched adjustment was correct
%          and the raw replication-delay was a geometry-selection artefact.
%   ratio clearly != 1          -> inhibitor DOES change nuclear volume
%       => volume may be a MEDIATOR; adjusting for it may have removed a real effect.
%
% INPUTS  (the already-loaded arms from paper07_chk1delay; no reload)
%   Ts        : 1xC cell of extractShapeFeatures tables (InterphaseNucVolMean,
%               DropletID, CycleInDroplet, Position, Droplet).
%   preds     : 1xC cell of applyPhaseClassifier tables (PhasePred + keys); phase is
%               attached where available (unclassified cycles keep NaN phase).
%   dataSets  : 1xC cell of dataSet structs (.cycle has START_MINUTE, keyed on
%               POS_ID/TRACK_ID/CYCLE_ID).
%   condNames : 1xC condition labels.
%   opts (name-value)
%     .controlName : reference arm. default condNames(1)
%     .phaseCol    : phase column in preds. default "PhasePred"
%     .nBoot       : droplet-cluster bootstrap resamples. default 2000
%     .phases      : phases for the per-phase breakdown. default [1 2 3]
%
% OUTPUT struct
%   .cycles    : per-cycle table (Condition, DropletID, CycleInDroplet, NucVol,
%                StartTime, Phase).
%   .overall   : struct — median volume per arm, unadjusted Mann-Whitney p, and the
%                START-TIME-ADJUSTED control/other volume ratio with bootstrap CI/p.
%   .byPhase   : table — per phase: n, medians, control/other ratio, ranksum p.
%   .opts      : resolved options.

arguments
    Ts       cell
    preds    cell
    dataSets cell
    condNames string
    opts.controlName string = ""
    opts.phaseCol (1,1) string = "PhasePred"
    opts.nBoot (1,1) double = 2000
    opts.phases (1,:) double = [1 2 3]
end
C = numel(Ts);
assert(numel(preds)==C && numel(dataSets)==C && numel(condNames)==C, ...
    "Ts, preds, dataSets and condNames must be the same length.");
if strlength(opts.controlName)==0, opts.controlName = condNames(1); end

% ---- per-cycle table (ALL valid cycles; phase attached where available) -----
parts = cell(C,1);
for i = 1:C
    parts{i} = armTable(Ts{i}, preds{i}, dataSets{i}, condNames(i), opts.phaseCol);
end
G = vertcat(parts{:});
G = G(isfinite(G.NucVol) & G.NucVol>0 & isfinite(G.StartTime), :);
G.logVol = log10(G.NucVol);
out.cycles = G;
out.opts   = opts;

isControl = G.Condition == opts.controlName;
other = condNames(condNames~=opts.controlName);
otherLbl = strjoin(other, "+");

% ---- overall (unconditional) ------------------------------------------------
ov = struct();
ov.medControl = median(G.NucVol(isControl));
ov.medOther   = median(G.NucVol(~isControl));
ov.ratioRaw   = ov.medControl / ov.medOther;
ov.pRanksum   = ranksum(G.NucVol(isControl), G.NucVol(~isControl));

% start-time-adjusted control/other volume ratio (log10 volume regression):
%   logVol ~ b0 + b1*isControl + b2*StartTime ; ratio = 10^b1 (same developmental time)
[ov.ratioAdj, ov.ratioAdjCI, ov.ratioAdjP, ov.nBootUsed] = ...
    adjustedRatio(G, opts.controlName, condNames, opts.nBoot);
out.overall = ov;

% ---- per-phase breakdown ----------------------------------------------------
ph = opts.phases(:).';
Phase = strings(0,1); nCtrl=[]; nOther=[]; medC=[]; medO=[]; ratio=[]; pRS=[];
for p = ph
    inC = isControl & G.Phase==p;
    inO = ~isControl & G.Phase==p;
    if nnz(inC)<3 || nnz(inO)<3, continue; end
    Phase(end+1,1) = "P"+p;                                  %#ok<AGROW>
    nCtrl(end+1,1) = nnz(inC);  nOther(end+1,1) = nnz(inO);  %#ok<AGROW>
    medC(end+1,1)  = median(G.NucVol(inC));                  %#ok<AGROW>
    medO(end+1,1)  = median(G.NucVol(inO));                  %#ok<AGROW>
    ratio(end+1,1) = medC(end)/medO(end);                    %#ok<AGROW>
    pRS(end+1,1)   = ranksum(G.NucVol(inC), G.NucVol(inO));  %#ok<AGROW>
end
vnames = ["Phase", "n_"+opts.controlName, "n_"+otherLbl, ...
          "med_"+opts.controlName, "med_"+otherLbl, "ratio_ctrl_over_other", "pRanksum"];
out.byPhase = table(Phase, nCtrl, nOther, medC, medO, ratio, pRS, 'VariableNames', vnames);

% ---- report -----------------------------------------------------------------
fprintf("== compareNuclearVolume: does the inhibitor change nuclear volume? (control='%s') ==\n", ...
    opts.controlName);
fprintf("   UNCONDITIONAL: median %s=%.0f, median %s=%.0f um^3  (raw ratio %.2f, Mann-Whitney p=%.3g)\n", ...
    opts.controlName, ov.medControl, otherLbl, ov.medOther, ov.ratioRaw, ov.pRanksum);
fprintf("   start-time-adjusted %s/%s volume ratio = %.2f  95%%CI [%.2f, %.2f]  p=%.3g  (bootstrap n=%d)\n", ...
    opts.controlName, otherLbl, ov.ratioAdj, ov.ratioAdjCI(1), ov.ratioAdjCI(2), ov.ratioAdjP, ov.nBootUsed);
fprintf("   per-phase nuclear-volume ratio (control/%s):\n", otherLbl);
disp(out.byPhase);
if ov.ratioAdjP >= 0.05 || (ov.ratioAdjCI(1) < 1 && ov.ratioAdjCI(2) > 1)
    fprintf("   => volume ratio not distinguishable from 1: inhibitor does NOT clearly change nuclear volume\n");
    fprintf("      (supports volume-as-CONFOUNDER; the geometry adjustment was appropriate).\n");
else
    fprintf("   => inhibitor DOES shift nuclear volume: volume may be a MEDIATOR (adjustment may over-correct).\n");
end
end

% =====================================================================
% Local helpers
% =====================================================================

function G = armTable(T, pred, dataSet, condName, phaseCol)
%ARMTABLE  One arm -> {Condition,DropletID,CycleInDroplet,NucVol,StartTime,Phase}.
    tvn = string(T.Properties.VariableNames);
    need = ["Position","Droplet","CycleInDroplet","DropletID","InterphaseNucVolMean"];
    miss = need(~ismember(need,tvn));
    assert(isempty(miss), "%s: Ts missing column(s): %s", condName, strjoin(miss,", "));
    c = dataSet.cycle;
    assert(ismember("START_MINUTE", string(c.Properties.VariableNames)), ...
        "%s: dataSet.cycle has no START_MINUTE (run calcCycleAdditionalFeatures).", condName);
    cKey = string(c.POS_ID)+"_"+string(c.TRACK_ID)+"_"+string(c.CYCLE_ID);
    tKey = string(T.Position)+"_"+string(T.Droplet)+"_"+string(T.CycleInDroplet);
    [tf, loc] = ismember(tKey, cKey);
    n = height(T);
    startT = nan(n,1); startT(tf) = c.START_MINUTE(loc(tf));

    G = table();
    G.Condition      = repmat(string(condName), n, 1);
    G.DropletID      = string(T.DropletID);
    G.CycleInDroplet = double(T.CycleInDroplet);
    G.NucVol         = double(T.InterphaseNucVolMean);
    G.StartTime      = startT;
    G.Phase          = nan(n,1);

    % attach phase where classified (left join)
    pvn = string(pred.Properties.VariableNames);
    pc = phaseCol; if ~ismember(pc,pvn), pc = "PhasePred"; end
    if all(ismember(["DropletID","CycleInDroplet",pc], pvn))
        pk = string(pred.DropletID)+"_"+string(pred.CycleInDroplet);
        gk = G.DropletID+"_"+string(G.CycleInDroplet);
        [ptf, ploc] = ismember(gk, pk);
        G.Phase(ptf) = double(pred.(char(pc))(ploc(ptf)));
    end
end

function [ratio, ci, p, nUsed] = adjustedRatio(G, controlName, condNames, nBoot)
%ADJUSTEDRATIO  control/other nuclear-volume ratio at matched cycle start time:
%   logVol ~ b0 + b1*isControl + b2*StartTime ; ratio = 10^b1. Droplet-cluster
%   bootstrap (stratified by condition) for CI and a two-sided p vs ratio = 1.
    ratio = 10^fitCoef(G, controlName);
    C = numel(condNames);
    uidByCond = cell(C,1);
    for i=1:C, uidByCond{i} = unique(G.DropletID(G.Condition==condNames(i))); end
    rng(23,"twister");
    b1 = nan(nBoot,1);
    for it = 1:nBoot
        pick = strings(0,1);
        for i=1:C
            u = uidByCond{i}; if isempty(u), continue; end
            pick = [pick; u(randi(numel(u),numel(u),1))]; %#ok<AGROW>
        end
        idx = expandByDraw(G.DropletID, pick);
        if isempty(idx), continue; end
        b1(it) = fitCoef(G(idx,:), controlName);
    end
    b1 = b1(isfinite(b1));
    if isempty(b1), ci=[NaN NaN]; p=NaN; nUsed=0; return; end
    ci = 10.^prctile(b1,[2.5 97.5]);
    p  = 2*min(mean(b1<=0), mean(b1>=0));
    p  = min(max(p, 1/(numel(b1)+1)), 1);
    nUsed = numel(b1);
end

function b1 = fitCoef(G, controlName)
    ic = double(G.Condition==controlName);
    X = [ones(height(G),1), ic, G.StartTime];
    if rank(X) < size(X,2), b1 = NaN; return; end
    b = X \ G.logVol;
    b1 = b(2);
end

function idx = expandByDraw(dropletID, drawnIDs)
    [uDraw,~,ic] = unique(drawnIDs);
    cnt = accumarray(ic,1);
    idx = [];
    for j=1:numel(uDraw)
        rows = find(dropletID==uDraw(j));
        if isempty(rows), continue; end
        idx = [idx; repmat(rows, cnt(j),1)]; %#ok<AGROW>
    end
end
