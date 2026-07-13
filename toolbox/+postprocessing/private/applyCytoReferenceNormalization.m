% Private helper shared within +postprocessing (see extractShapeFeatures.m).
function normCycles = applyCytoReferenceNormalization(normCycles, cycleNumbers, cytoRef, P)
%APPLYCYTOREFERENCENORMALIZATION  B-plan signal-level batch normalization.
%
% Rescales amplitude-bearing cycle traces by the batch's cytoplasm-only (Nuc(-))
% reference amplitude so that features become comparable across imaging days
% WITHOUT the phase-composition contamination of a within-batch feature z-score.
% Because the trough baseline and trough->peak swing come from Nuc(-) droplets,
% the scale does not depend on how many Phase-1 cycles a batch happens to hold.
%
%   absolute channels (total/nuc/cyto) : (x - baseline_k) / swing_k
%   difference channels (nucMinusCyto/totalMinusCyto) : x / swing_k   (baseline cancels)
%   ratio / volume channels : left untouched (ratios are already amplitude-self-
%     normalizing and thus batch-robust; volumes are not Cdk1 activity)
%
% baseline_k / swing_k are the cyto-only trough / swing for cycle-number k, with
% fallback to the batch-level medians when a cycle number is under-sampled, and a
% no-op (identity) when the reference carries no amplitude (older reference .mat).

    if ~isfield(P, "useCytoRefAmplitudeNormalization") || ~P.useCytoRefAmplitudeNormalization
        return;
    end
    if ~isfield(cytoRef, "swingBatch") || isnan(cytoRef.swingBatch) || cytoRef.swingBatch <= 0
        warning("applyCytoReferenceNormalization:noAmplitude", ...
            "Cyto reference has no usable amplitude; skipping B-plan normalization (traces left in raw units).");
        return;
    end

    absChannels = ["total", "nuc", "cyto"];
    diffChannels = ["nucMinusCyto", "totalMinusCyto"];
    maxK = numel(cytoRef.swingByCycle);
    n = size(normCycles.total, 1);

    for c = 1:n
        k = cycleNumbers(c);

        swing = cytoRef.swingBatch;
        if ~isnan(k) && k >= 1 && k <= maxK && ~isnan(cytoRef.swingByCycle(k)) && cytoRef.swingByCycle(k) > 0
            swing = cytoRef.swingByCycle(k);
        end

        baseline = cytoRef.baselineBatch;
        if ~isnan(k) && k >= 1 && k <= maxK && ~isnan(cytoRef.baselineByCycle(k))
            baseline = cytoRef.baselineByCycle(k);
        end
        if isnan(baseline), baseline = 0; end

        for j = 1:numel(absChannels)
            ch = absChannels(j);
            normCycles.(ch)(c, :) = (normCycles.(ch)(c, :) - baseline) / swing;
        end
        for j = 1:numel(diffChannels)
            ch = diffChannels(j);
            normCycles.(ch)(c, :) = normCycles.(ch)(c, :) / swing;
        end
    end
end
