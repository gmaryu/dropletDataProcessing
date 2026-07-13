% Private helper shared within +postprocessing (see extractShapeFeatures.m).
function [cytoRef, phase, nPhasePoints] = loadCytoplasmicReference(refPathOrDir)

    % Accept either a full path to the reference .mat, or a folder containing
    % the default-named file. This lets each condition/batch keep its own
    % cytoplasmic reference without overwriting.
    if endsWith(string(refPathOrDir), ".mat", "IgnoreCase", true) && isfile(refPathOrDir)
        refFile = char(refPathOrDir);
    else
        refFile = fullfile(refPathOrDir, "cytoplasm_only_reference_peak2peak.mat");
    end

    load(refFile, ...
        "cytoTemplateByCycle_peak2peak", ...
        "cytoTemplateMedianByCycle_peak2peak", ...
        "cytoThresholdCorrByCycle_peak2peak", ...
        "cytoThresholdRMSEByCycle_peak2peak", ...
        "cytoReferenceSummary_peak2peak", ...
        "phase", ...
        "nPhasePoints");

    cytoRef.templateMean = cytoTemplateByCycle_peak2peak;
    cytoRef.templateMedian = cytoTemplateMedianByCycle_peak2peak;
    cytoRef.thresholdCorr = cytoThresholdCorrByCycle_peak2peak;
    cytoRef.thresholdRMSE = cytoThresholdRMSEByCycle_peak2peak;
    cytoRef.summary = cytoReferenceSummary_peak2peak;

    % --- Absolute cytoplasmic amplitude per cycle number (for B-plan signal-
    % level normalization). The cyto-only trough baseline and trough->peak swing
    % are phase-composition-independent (derived from Nuc(-) droplets), so they
    % give a batch scale that does not depend on how many Phase-1 cycles a batch
    % happens to contain. Loaded defensively: older reference .mat files may lack
    % cytoCycleInfo_peak2peak, in which case amplitude fields are left empty.
    cytoRef = attachCytoAmplitude(cytoRef, refFile, size(cytoRef.templateMean, 1));

    fprintf("Loaded cytoplasmic reference: %s\n", refFile);
end

function cytoRef = attachCytoAmplitude(cytoRef, refFile, maxCycleNumber)

    cytoRef.baselineByCycle = nan(maxCycleNumber, 1);   % cyto trough per cycle number
    cytoRef.swingByCycle = nan(maxCycleNumber, 1);      % cyto trough->peak swing per cycle number
    cytoRef.baselineBatch = NaN;                        % robust batch-level fallback
    cytoRef.swingBatch = NaN;
    cytoRef.amplitudeSource = "unavailable";

    vars = who("-file", refFile);
    if ~ismember("cytoCycleInfo_peak2peak", vars)
        warning("loadCytoplasmicReference:noAmplitude", ...
            "%s lacks cytoCycleInfo_peak2peak; cyto-reference amplitude normalization unavailable (regenerate the reference).", refFile);
        return;
    end

    S = load(refFile, "cytoCycleInfo_peak2peak");
    info = S.cytoCycleInfo_peak2peak;

    ok = info.IsValidCycle & ~isnan(info.AmplitudeMaxMinusMin);
    baseline = info.TroughValue;                 % detected cytoplasmic trough
    swing = info.AmplitudeMaxMinusMin;           % robust (does not need trough detection)

    cytoRef.baselineBatch = median(baseline(ok & ~isnan(baseline)), "omitnan");
    cytoRef.swingBatch = median(swing(ok), "omitnan");

    for k = 1:maxCycleNumber
        rows = ok & info.CycleInDroplet == k;
        if any(rows)
            cytoRef.swingByCycle(k) = median(swing(rows), "omitnan");
            b = baseline(rows);
            cytoRef.baselineByCycle(k) = median(b(~isnan(b)), "omitnan");
        end
    end
    cytoRef.amplitudeSource = "cytoCycleInfo_peak2peak(TroughValue,AmplitudeMaxMinusMin)";
end

