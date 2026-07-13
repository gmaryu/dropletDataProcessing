% Private helper shared within +postprocessing (see extractShapeFeatures.m).
function featuresRaw = smoothAndDeriveSignals(raw, P)

    featuresRaw.totalDetect = smoothTraceMatrixNoBridge(raw.total, P.detectSmoothWindow);

    featuresRaw.total = smoothTraceMatrixNoBridge(raw.total, P.featureSmoothWindow);
    featuresRaw.nuc = smoothTraceMatrixNoBridge(raw.nuc, P.featureSmoothWindow);
    featuresRaw.cyto = smoothTraceMatrixNoBridge(raw.cyto, P.featureSmoothWindow);
    featuresRaw.nucVol = smoothTraceMatrixNoBridge(raw.nucVol, P.featureSmoothWindow);
    featuresRaw.dropletVol = smoothTraceMatrixNoBridge(raw.dropletVol, P.featureSmoothWindow);
    featuresRaw.NCvolRatio = smoothTraceMatrixNoBridge(raw.NCvolRatio, P.featureSmoothWindow);

    epsilon = 1e-6;
    featuresRaw.nucCytoRatio = featuresRaw.nuc ./ (featuresRaw.cyto + epsilon);
    featuresRaw.nucMinusCyto = featuresRaw.nuc - featuresRaw.cyto;
    % Total(whole-droplet)-vs-cytoplasm channels: does the nucleus's interphase
    % activity actually move whole-droplet behaviour away from the cytoplasm?
    % Ratio form is amplitude-self-normalizing (nuclear-size robust); the raw
    % difference keeps absolute magnitude (rescaled later by B-plan cyto-ref).
    featuresRaw.totalCytoRatio = featuresRaw.total ./ (featuresRaw.cyto + epsilon);
    featuresRaw.totalMinusCyto = featuresRaw.total - featuresRaw.cyto;
end

