function tbl = applyPhaseClassifier(T, model, opts)
%APPLYPHASECLASSIFIER  Apply a trained phase classifier to a NEW batch.
%
% Scores a new experiment (e.g. a perturbed condition) with an ALREADY-TRAINED
% supervised model from postprocessing.runPhaseClassifierSupervised — without
% retraining. This is the correct way to ask "does the perturbation move the
% phases?": retraining on the new data would absorb the very effect you are
% testing for.
%
% THREE THINGS THAT MUST BE TRUE
%   1. The new batch needs its OWN cytoplasm-only reference (Nuc(-) droplets from
%      that day), passed to extractShapeFeatures as refPath. CytoDistanceCorr is
%      measured against that reference, and the B-plan amplitude normalisation
%      uses its trough/swing. Without it the features are not comparable.
%   2. Standardisation uses the MODEL's stored mean/std (model.mu_/model.std_),
%      never the new batch's own statistics. Re-z-scoring per batch destroys the
%      genuine phase-composition difference between batches (that was a real bug
%      we diagnosed: it pushed Phase-1-like cycles across the boundary).
%   3. The model only interpolates. If the perturbation produces Cdk1 dynamics
%      outside the training feature space, predictions are extrapolations and the
%      posterior can be confidently wrong. Use the returned Novelty column
%      (Mahalanobis distance to the nearest training class centre) to flag those
%      cycles — it catches what PostConfidence misses.
%
% USAGE
%   Tnew = postprocessing.extractShapeFeatures(nucDataNew, dataSetNew, traceInfoNew, refPathNew);
%   S    = load(fullfile("results","supervised_phase_model.mat"), "model");
%   pred = postprocessing.applyPhaseClassifier(Tnew, S.model, "batchName","20261101_Chk1i");
%
% INPUTS
%   T     : extractShapeFeatures output table for the new batch
%   model : the .model field from runPhaseClassifierSupervised (mu_, std_, mdl,
%           featNames, discrimType, confThreshold)
%   opts  : batchName, xVar/yVar/sizeVar (context columns carried through),
%           noveltyThreshold (Mahalanobis distance above which a cycle is flagged)
%
% OUTPUT table (valid cycles only): BatchName, PhasePred, PostConfidence,
%   Transitional, Novelty, IsExtrapolated, DropletID, CycleInDroplet + context.

arguments
    T table
    model struct
    opts.batchName string = ""
    opts.xVar (1,1) string = "InterphaseNCvolRatioMean"
    opts.yVar (1,1) string = "CycleLength"
    opts.sizeVar (1,1) string = "InterphaseDropletVolMean"
    opts.noveltyThreshold (1,1) double = 3   % Mahalanobis distance (~3 SD) = outside training space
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

% --- FIXED standardisation: the training set's stats, never the new batch's ---
Z = (X(rowok,:) - model.mu_) ./ model.std_;

[ph, score] = predict(model.mdl, Z);
conf = max(score, [], 2);
nov  = noveltyScore(Z, model.mdl);

tbl = table();
if strlength(opts.batchName) > 0
    tbl.BatchName = repmat(opts.batchName, sum(rowok), 1);
end
tbl.PhasePred      = ph;
tbl.PostConfidence = conf;
tbl.Transitional   = conf < model.confThreshold;
tbl.Novelty        = nov;
tbl.IsExtrapolated = nov > opts.noveltyThreshold;
for v = [opts.xVar opts.yVar opts.sizeVar]
    if ismember(v, vn), tbl.(char(v)) = T.(char(v))(rowok); end
end
if ismember("DropletID", vn),      tbl.DropletID      = string(T.DropletID(rowok)); end
if ismember("CycleInDroplet", vn), tbl.CycleInDroplet = T.CycleInDroplet(rowok);    end

fprintf("applyPhaseClassifier: %d/%d cycles scored | P1=%d P2=%d P3=%d | transitional %.1f%% | extrapolated %.1f%%\n", ...
    sum(rowok), height(T), sum(ph==1), sum(ph==2), sum(ph==3), ...
    100*mean(tbl.Transitional), 100*mean(tbl.IsExtrapolated));
if mean(tbl.IsExtrapolated) > 0.10
    warning("applyPhaseClassifier:extrapolation", ...
        "%.0f%% of cycles fall outside the training feature space (Novelty > %.1f). The perturbation may produce dynamics the model never saw — inspect before trusting the labels.", ...
        100*mean(tbl.IsExtrapolated), opts.noveltyThreshold);
end
end

% =====================================================================

function nov = noveltyScore(Z, mdl)
% Mahalanobis distance to the NEAREST training class centre, in the model's
% (z-scored) feature space. Large = the cycle sits where no training data lived,
% i.e. the label is an extrapolation regardless of how high the posterior is.
    Mu = mdl.Mu; S = mdl.Sigma;
    K = size(Mu,1);
    d2 = nan(size(Z,1), K);
    if ismatrix(S)                       % linear / pseudolinear: pooled covariance
        Si = pinv(S);
        for k = 1:K
            D = Z - Mu(k,:);
            d2(:,k) = sum((D*Si).*D, 2);
        end
    else                                 % quadratic: per-class covariance
        for k = 1:K
            Si = pinv(S(:,:,k));
            D = Z - Mu(k,:);
            d2(:,k) = sum((D*Si).*D, 2);
        end
    end
    nov = sqrt(min(d2, [], 2));
end
