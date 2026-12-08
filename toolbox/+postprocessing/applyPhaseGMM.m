function tbl = applyPhaseGMM(T, model, opts)
%APPLYPHASEGMM  Apply a trained (transferred) phase GMM to a NEW batch.
%
% Unsupervised counterpart of postprocessing.applyPhaseClassifier. Scores a new
% experiment with the cluster geometry fitted on the representative CONTROL batch
% by postprocessing.runPhaseGMM — without refitting. Use it alongside
% the supervised classifier: if the unsupervised GMM (which never saw the manual
% labels) and the supervised LDA agree on a perturbed batch, the call is much
% harder to dismiss as a quirk of the label set.
%
% SAME THREE RULES AS THE SUPERVISED APPLY
%   1. The new batch needs its OWN cytoplasm-only (Nuc(-)) reference for
%      extractShapeFeatures — CytoDistanceCorr and the B-plan amplitude
%      normalisation are measured against it.
%   2. Standardisation uses the model's stored mean_/std_ (the fitted reference
%      frame — pooled across the training batches, or the representative batch,
%      depending on how runPhaseGMM was fit), NEVER the new batch's own —
%      re-z-scoring per batch destroys genuine phase-composition differences.
%   3. The fitted geometry only interpolates. A perturbation can create a state
%      the control batch never contained; the GMM must still assign it to its
%      nearest component, and the posterior can be confidently wrong. Read the
%      Novelty column (Mahalanobis distance to the nearest component) — it is the
%      check that PostConfidence cannot provide.
%
% USAGE
%   G    = load(fullfile("results","phase_gmm_model.mat"), "model");   % saved by runPhaseGMM
%   Tnew = postprocessing.extractShapeFeatures(nucDataNew, dataSetNew, traceInfoNew, refPathNew);
%   pred = postprocessing.applyPhaseGMM(Tnew, G.model, "batchName","20261101_Chk1i");
%
% INPUTS
%   T     : extractShapeFeatures output table for the new batch
%   model : the .model field from runPhaseGMM
%           (fields: model [gmdistribution], phaseMap, mean_, std_, featNames)
%   opts  : batchName, xVar/yVar/sizeVar, noveltyThreshold
%
% OUTPUT table (valid cycles only): BatchName, PhaseGMM, PostConfidence,
%   Transitional, Novelty, IsExtrapolated, DropletID, CycleInDroplet + context.

arguments
    T table
    model struct
    opts.batchName string = ""
    opts.xVar (1,1) string = "InterphaseNCvolRatioMean"
    opts.yVar (1,1) string = "CycleLength"
    opts.sizeVar (1,1) string = "InterphaseDropletVolMean"
    opts.confThreshold (1,1) double = 0.6
    opts.noveltyThreshold (1,1) double = 3
end

fn = string(model.featNames);
vn = string(T.Properties.VariableNames);
missing = fn(~ismember(fn, vn));
assert(isempty(missing), ...
    "New batch is missing feature column(s): %s. Re-run extractShapeFeatures with the current toolbox.", ...
    strjoin(missing, ", "));

X = nan(height(T), numel(fn));
for j = 1:numel(fn), X(:,j) = T.(char(fn(j))); end
rowok = T.IsValidCycle & all(~isnan(X), 2);
assert(any(rowok), "No valid cycles with complete features in this batch.");

% --- FIXED standardisation with the fitted model's stats (pooled or rep batch) ---
Z = (X(rowok,:) - model.mean_) ./ model.std_;

gm = model.model;
P  = posterior(gm, Z);
[conf, rawlbl] = max(P, [], 2);
ph  = model.phaseMap(rawlbl);
nov = noveltyGMM(Z, gm);

tbl = table();
if strlength(opts.batchName) > 0
    tbl.BatchName = repmat(opts.batchName, sum(rowok), 1);
end
tbl.PhaseGMM       = ph;
tbl.PostConfidence = conf;
tbl.Transitional   = conf < opts.confThreshold;
tbl.Novelty        = nov;
tbl.IsExtrapolated = nov > opts.noveltyThreshold;
for v = [opts.xVar opts.yVar opts.sizeVar]
    if ismember(v, vn), tbl.(char(v)) = T.(char(v))(rowok); end
end
if ismember("DropletID", vn),      tbl.DropletID      = string(T.DropletID(rowok)); end
if ismember("CycleInDroplet", vn), tbl.CycleInDroplet = T.CycleInDroplet(rowok);    end

fprintf("applyPhaseGMM: %d/%d cycles scored | P1=%d P2=%d P3=%d | transitional %.1f%% | extrapolated %.1f%%\n", ...
    sum(rowok), height(T), sum(ph==1), sum(ph==2), sum(ph==3), ...
    100*mean(tbl.Transitional), 100*mean(tbl.IsExtrapolated));
if mean(tbl.IsExtrapolated) > 0.10
    warning("applyPhaseGMM:extrapolation", ...
        "%.0f%% of cycles sit outside the fitted cluster geometry (Novelty > %.1f) — the perturbation may produce a state the control batch never contained.", ...
        100*mean(tbl.IsExtrapolated), opts.noveltyThreshold);
end
end

% =====================================================================

function nov = noveltyGMM(Z, gm)
% Mahalanobis distance to the NEAREST mixture component. Handles both 'diagonal'
% (Sigma is 1 x d x K) and 'full' (d x d x K) covariance forms.
    K = gm.NumComponents;
    d2 = nan(size(Z,1), K);
    for k = 1:K
        S = gm.Sigma(:,:,k);
        if size(S,1) == 1
            Si = diag(1 ./ S(:));      % diagonal covariance
        else
            Si = pinv(S);              % full covariance
        end
        D = Z - gm.mu(k,:);
        d2(:,k) = sum((D*Si).*D, 2);
    end
    nov = sqrt(min(d2, [], 2));
end
