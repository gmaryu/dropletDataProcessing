%% paper02_cytoRef.m  —  cytoplasm-only (Nuc-) reference panels for ONE experiment
%
% Second paper-panel driver (the "cytoplasm reference" figure). It documents the
% Nuc(-) cytoplasm-only Cdk1 waveform that every downstream shape feature is scored
% against: build the reference from ONE experiment's cytoplasm-only droplets, then
% show what that reference looks like (raster of raw cycles, normalized cycle spread,
% cycle-specific templates, and the LOO variability thresholds).
%
% WHY this figure exists: extractShapeFeatures rescales every Nuc(+) cycle by this
% batch's cyto-only reference (the B-plan amplitude normalization) and measures each
% cycle's CytoDistanceCorr against these templates. The reference therefore defines
% the "normal cytoplasmic oscillation" baseline; this panel makes that baseline, and
% its cycle-to-cycle variability, visible before any Nuc(+) phase model is applied.
%
% Layers (see the paper-panel pipeline design):
%   compute : toolbox/+visualization/buildCytoplasmReference (writes the reference .mat)
%   plot    : toolbox/+visualization/plotRaster + local styled re-plots of the ref
%   driver  : this file                 (build -> load -> plot -> save)  <- ONE dataset
%
% Panels (each saved as its own cm-sized figure, png 300 dpi + fig):
%   R   raster                cyt-droplet peak/trough raster over time (plotRaster)
%   N   normalized_cycles     all valid phase-normalized cyto cycles (gray) + mean
%   T   cycle_templates       cycle-specific mean templates, colored by cycle number
%   Th  variability_threshold LOO waveform distance (1-corr) vs cycle: median / p95 /
%                             median+3MAD detection threshold used downstream
%
% This driver builds a SELF-CONTAINED paper copy of the reference under results/ using
% the pipeline signal column (cfg.signalCol); it does NOT overwrite the production
% reference at exports/<experiment>/cytoplasm_only_reference_peak2peak.mat that
% loadPostprocessedBatch reads. To promote this copy to production, copy the built
% reference .mat into the experiment's exports folder yourself.
%
% Output: results/cytoRef/<experiment>/   (idempotent; overwrites on re-run).

%% ---- pick the ONE dataset this driver describes -----------------------------
targetKey  = "20250613_CHIR124";   % control arm of the 2024-09-26 CHIR124 experiment
cytVar     = "control_cyt";        % Nuc(-) cytoplasm-only sibling in the same .mat
rebuildRef = false;                % true = always rebuild; false = reuse existing .mat

cfg  = paper00_config;             % paths, registry, figure style, loader
spec = cfg.figSpec;                % fonts / colours / axSpec
r    = cfg.registry(char(targetKey));

%% ---- output folders --------------------------------------------------------
outDir = fullfile(cfg.outRoot, "cytoRef", targetKey);
refDir = fullfile(outDir, "reference");          % where the built reference .mat lives
if ~isfolder(outDir), mkdir(outDir); end

%% ---- compute: build the cytoplasm-only reference ---------------------------
% buildCytoplasmReference reshapes THIS experiment's Nuc(-) droplets and writes
% cytoplasm_only_reference_peak2peak.mat (+ its own diagnostic PNGs) into refDir.
% The build is the slow step, so it is cached: an existing reference .mat is reused
% unless rebuildRef is set (or the file is missing). The panels below only read it.
refFile = fullfile(refDir, "cytoplasm_only_reference_peak2peak.mat");
if rebuildRef || ~isfile(refFile)
    refFile = visualization.buildCytoplasmReference(cfg.analysisRoot, r.experiment, r.matFile, ...
        "DatasetVar", cytVar, "SignalCol", cfg.signalCol, "SaveDir", refDir);
else
    fprintf("paper02_cytoRef: reusing existing reference %s\n", refFile);
end

R = load(refFile);   % struct with every cyto*_peak2peak field + phase / nPhasePoints

%% ---- load Nuc(-) dataSet (for the raster) ----------------------------------
cyt = loadSibling(cfg, targetKey, cytVar);
fprintf("paper02_cytoRef: %s  Nuc(-)=%d droplets, valid cyto cycles=%d\n", ...
    targetKey, sum(cyt.dataSet.info.IGNORED == 0), sum(R.cytoCycleInfo_peak2peak.IsValidCycle));

%% ---- Panel R: raster of cyto-droplet cycles --------------------------------
visualization.plotRaster(cyt.dataSet, "MarkerSize", 6);
fR = gcf;
title(gca, "Nuc(-) cytoplasm-only cycles");
applyAxSpec(gca, spec);
savePanel(fR, outDir, "raster");

%% ---- Panel N: normalized cyto cycles (spread) + mean -----------------------
fN = localNormalizedCycles(R, spec);
savePanel(fN, outDir, "normalized_cycles");

%% ---- Panel T: cycle-specific mean templates --------------------------------
fT = localCycleTemplates(R, spec);
savePanel(fT, outDir, "cycle_templates");

%% ---- Panel Th: LOO waveform-distance variability thresholds ----------------
fTh = localVariabilityThreshold(R, spec);
savePanel(fTh, outDir, "variability_threshold");

%% ---- console summary -------------------------------------------------------
fprintf("\n================ paper02 cytoRef built ================\n");
fprintf(" dataset   : %s  (Nuc- = %s)\n", targetKey, cytVar);
fprintf(" signal    : %s\n", cfg.signalCol);
fprintf(" reference : %s\n", refFile);
fprintf(" panels    : raster, normalized_cycles, cycle_templates, variability_threshold\n");
fprintf(" saved to  : %s\n", outDir);
fprintf("=======================================================\n");


% =====================================================================
% Local helpers (driver-private; read the built reference struct R)
% =====================================================================

function B = loadSibling(cfg, datasetKey, siblingVar)
%LOADSIBLING  Load a sibling condition (e.g. control_cyt) of a registry dataset.
%   Same experiment / matFile as the registry key, but a different dataset struct.
%   RefPath is left default ("" -> experiment folder); the raster needs only the
%   droplet cycle table, not the cytoplasmic reference.
    r = cfg.registry(char(datasetKey));
    B = postprocessing.loadPostprocessedBatch(cfg.analysisRoot, r.experiment, r.matFile, ...
            r.signalCol, "DatasetVar", siblingVar);
end

function f = localNormalizedCycles(R, spec)
%LOCALNORMALIZEDCYCLES  Panel N: every valid phase-normalized cyto cycle (thin gray)
%   with the pooled mean overlaid. Shows the raw spread of the cytoplasmic waveform
%   the reference is distilled from, on the common [0,1] peak-to-peak phase axis.
    phase = R.phase(:)';
    valid = R.cytoCycleInfo_peak2peak.IsValidCycle;
    Y     = R.cytoCyclesNorm_peak2peak(valid, :);

    f  = figure("Units", "centimeters", "Position", [2, 2, 6, 5]);
    ax = gca; hold(ax, "on");
    for i = 1:size(Y, 1)
        plot(ax, phase, Y(i, :), "Color", [0.8, 0.8, 0.8, 0.5], "LineWidth", 0.25, ...
            "HandleVisibility", "off");
    end
    hMean = plot(ax, phase, mean(Y, 1, "omitnan"), "-", "Color", spec.colBlue, "LineWidth", 2);
    xlabel(ax, "Normalized phase (peak-to-peak)");
    ylabel(ax, "Normalized Cdk1 activity");
    xlim(ax, [0, 1]); ylim(ax, [-0.05, 1.05]);
    legend(ax, hMean, sprintf("mean (n=%d)", size(Y, 1)), "Location", "south", "Box", "off");
    set(ax, "XGrid", "off", "YGrid", "on");
    applyAxSpec(ax, spec);
end

function f = localCycleTemplates(R, spec)
%LOCALCYCLETEMPLATES  Panel T: cycle-specific mean templates, one line per cycle
%   number (colored by cycle). Only cycles with enough valid segments to form a
%   template appear (the rest are all-NaN rows).
    phase = R.phase(:)';
    T     = R.cytoTemplateByCycle_peak2peak;      % maxCycle x nPhasePoints
    n     = R.nCyclesPerTemplate_peak2peak;
    cmap  = spec.cmap20;

    f  = figure("Units", "centimeters", "Position", [2, 2, 6.5, 5]);
    ax = gca; hold(ax, "on");
    h = []; lbl = {};
    for k = 1:size(T, 1)
        if all(isnan(T(k, :))), continue; end
        col = cmap(mod(k - 1, size(cmap, 1)) + 1, :);
        h(end+1)   = plot(ax, phase, T(k, :), "-", "Color", col, "LineWidth", 1.5); %#ok<AGROW>
        lbl{end+1} = sprintf("C%d (n=%d)", k, n(k));                                 %#ok<AGROW>
    end
    xlabel(ax, "Normalized phase (peak-to-peak)");
    ylabel(ax, "Normalized Cdk1 activity");
    xlim(ax, [0, 1]); ylim(ax, [-0.05, 1.05]);
    if ~isempty(h)
        legend(ax, h, lbl, "Location", "eastoutside", "Box", "off", "FontSize", 5);
    end
    set(ax, "XGrid", "off", "YGrid", "on");
    applyAxSpec(ax, spec);
end

function f = localVariabilityThreshold(R, spec)
%LOCALVARIABILITYTHRESHOLD  Panel Th: leave-one-out waveform distance (1 - Pearson r
%   to the held-out template) vs cycle number — median, 95th percentile, and the
%   median+3MAD detection threshold that downstream CytoDistanceCorr is compared to.
    S = R.cytoReferenceSummary_peak2peak;
    x = S.CycleNumber;
    ok = ~isnan(S.MedianDistanceCorr);   % cycles that had enough cycles for a template

    f  = figure("Units", "centimeters", "Position", [2, 2, 6, 5]);
    ax = gca; hold(ax, "on");
    hMed = plot(ax, x(ok), S.MedianDistanceCorr(ok),               "-o", "Color", spec.colBlue,  "LineWidth", 1.5, "MarkerSize", 4, "MarkerFaceColor", spec.colBlue);
    hP95 = plot(ax, x(ok), S.P95DistanceCorr(ok),                  "-o", "Color", spec.colGreen, "LineWidth", 1.5, "MarkerSize", 4, "MarkerFaceColor", spec.colGreen);
    hThr = plot(ax, x(ok), S.ThresholdCorr_MedianPlus3MAD(ok),     "--o", "Color", spec.colRed,  "LineWidth", 1.5, "MarkerSize", 4, "MarkerFaceColor", spec.colRed);
    xlabel(ax, "Cycle number");
    ylabel(ax, "Waveform distance (1 - r)");
    legend(ax, [hMed, hP95, hThr], {"median", "95th pct", "median+3MAD"}, ...
        "Location", "northwest", "Box", "off", "FontSize", 5);
    set(ax, "XGrid", "off", "YGrid", "on");
    if any(ok), xlim(ax, [min(x(ok)) - 0.5, max(x(ok)) + 0.5]); end
    applyAxSpec(ax, spec);
end

function applyAxSpec(ax, spec)
%APPLYAXSPEC  Apply the shared paper axis style (fonts / ticks) to one axes.
    set(ax, spec.axSpec{:});
end

function savePanel(f, outDir, stem)
%SAVEPANEL  Save one panel as an Illustrator-editable vector PDF, plus a PNG
%   preview and a .fig, into outDir.
%
%   The master is a vector PDF (ContentType="vector"), NOT EPS: EPS has no
%   transparency, so any alpha (MarkerFaceAlpha / FaceAlpha, used throughout
%   these panels) makes exportgraphics rasterise the WHOLE figure into one
%   flattened bitmap -- the "one big object" and, at high Resolution, the
%   freeze. PDF supports transparency and keeps every element a separate
%   editable object; open the .pdf directly in Illustrator. No Resolution is
%   passed for the vector file (it only affects the raster fallback).
    if ~isfolder(outDir); mkdir(outDir); end
    f.Renderer = "painters";   % vector renderer; opengl would rasterise
    exportgraphics(f, fullfile(outDir, stem + ".pdf"), "ContentType", "vector");
    exportgraphics(f, fullfile(outDir, stem + ".png"), "Resolution", 300);
    savefig(f, fullfile(outDir, stem + ".fig"));
end
