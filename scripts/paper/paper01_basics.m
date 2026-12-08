%% paper01_basics.m  —  dataset-characterisation panels for ONE experiment
%
% First paper-panel driver (the "basics" figure). It describes the raw composition
% and cell-cycle behaviour of a single control dataset, BEFORE any phase model is
% applied. Nothing here depends on results/models/ — this is the descriptive figure
% that motivates the rest of the paper.
%
% Layers (see the paper-panel pipeline design):
%   compute : toolbox/+postprocessing   (loadPostprocessedBatch)
%   plot    : toolbox/+visualization    (plotPeriodLength / plotDurationStartTime)
%   driver  : this file                 (load -> plot -> save)  <- ONE dataset
%
% Panels (each saved as its own cm-sized figure, png + fig):
%   A1 droplet_diameter      droplet-diameter histogram, all droplets pooled (1:3)
%   A2 sperm_count           sperm-count composition, all droplets pooled   (1:3)
%   B  period_by_cycle       cycle number x period-length swarm            (Nuc+)
%   C  duration_vs_starttime cycle duration vs start time, Nuc+ filled / Nuc- open,
%                            LOWESS trend + local-SD spread band per group
%   D  period_nuc_pm         period vs cycle number, Nuc(+) vs Nuc(-)      overlay
%
% Panels A1/A2 characterise the whole droplet population, so they POOL Nuc(+) and
% Nuc(-) (they are disjoint curations of the same droplet universe) into one
% distribution — the size/sperm make-up does not depend on nucleus presence.
%
% Nuc(+) = the curated nucleus-containing droplets (registry datasetVar, control_nuc).
% Nuc(-) = the cytoplasm-only droplets of the SAME experiment (control_cyt): no
% nucleus, so they set the baseline period this extract runs at with no N/C coupling.
%
% Output: results/basics/<experiment>/   (idempotent; overwrites on re-run).

%% ---- pick the ONE dataset this driver describes -----------------------------
targetKey = "20250613_CHIR124";   % control arm of the 2024-09-26 CHIR124 experiment
cytVar    = "control_cyt";         % Nuc(-) sibling condition in the same .mat

cfg  = paper00_config;             % paths, registry, figure style, loader
spec = cfg.figSpec;                % fonts / colours / axSpec

%% ---- load Nuc(+) and Nuc(-) ------------------------------------------------
nuc = cfg.load(targetKey);                        % Nuc(+): curated nucleus droplets
cyt = loadSibling(cfg, targetKey, cytVar);        % Nuc(-): cytoplasm-only droplets
fprintf("paper01_basics: %s  Nuc(+)=%d droplets, Nuc(-)=%d droplets\n", ...
    targetKey, sum(nuc.dataSet.info.IGNORED == 0), sum(cyt.dataSet.info.IGNORED == 0));

%% ---- output folder ---------------------------------------------------------
outDir = fullfile(cfg.outRoot, "basics", targetKey);
if ~isfolder(outDir), mkdir(outDir); end

%% ---- Panel A: droplet composition (Nuc+ and Nuc- pooled) -------------------
drops = pooledDroplets(nuc.dataSet.info, cyt.dataSet.info);   % all analysed droplets
fA1 = localDiameterHist(drops, spec);      % A1  droplet-diameter histogram (1:3)
savePanel(fA1, outDir, "droplet_diameter");
%fA2 = localSpermCountHist(drops, spec);    % A2  sperm-count composition   (1:3)
%savePanel(fA2, outDir, "sperm_count");

%% ---- Panel B: cycle number x period-length swarm (Nuc+) --------------------
fB = visualization.plotPeriodLength(nuc.dataSet, "Color", spec.colBlue, "MarkerSize", 6);
applyAxSpec(gca, spec);
savePanel(fB, outDir, "period_by_cycle");

%% ---- Panel C: cycle duration vs start time, Nuc(+) vs Nuc(-) ---------------
fC = localDurationStartTimeNucPM(nuc.dataSet, cyt.dataSet, spec);
savePanel(fC, outDir, "duration_vs_starttime");

%% ---- Panel D: period vs cycle number, Nuc(+) vs Nuc(-) ---------------------
fD = localPeriodByCycleNucPM(nuc.dataSet, cyt.dataSet, spec);
savePanel(fD, outDir, "period_nuc_pm");

%% ---- console summary -------------------------------------------------------
fprintf("\n================ paper01 basics built ================\n");
fprintf(" dataset   : %s\n", targetKey);
fprintf(" panels    : droplet_diameter, sperm_count, period_by_cycle, duration_vs_starttime, period_nuc_pm\n");
fprintf(" saved to  : %s\n", outDir);
fprintf("======================================================\n");


% =====================================================================
% Local helpers (driver-private; the two period panels reuse periodMatrix)
% =====================================================================

function B = loadSibling(cfg, datasetKey, siblingVar)
%LOADSIBLING  Load a sibling condition (e.g. control_cyt) of a registry dataset.
%   Same experiment / matFile as the registry key, but a different dataset struct.
%   RefPath is left default ("" -> experiment folder), correct for the control /
%   cytoplasm-only reference used by the basics panels.
    r = cfg.registry(char(datasetKey));
    B = postprocessing.loadPostprocessedBatch(cfg.analysisRoot, r.experiment, r.matFile, ...
            r.signalCol, "DatasetVar", siblingVar);
end

function plMat = periodMatrix(dataSet)
%PERIODMATRIX  droplets x cycles matrix of interphase-to-interphase period (min).
%   Period = successive peak-time differences, peak time = START_FRAME * FrameToMin
%   (plus the last cycle's END_FRAME). Same construction the library plot fns use.
    info  = dataSet.info(dataSet.info.IGNORED == 0, :);
    cyc   = dataSet.cycle(dataSet.cycle.IGNORED == 0, :);
    if isempty(cyc)
        plMat = [];
        return;
    end
    maxCyc = max(cyc.CYCLE_ID);
    ptm    = nan(height(info), maxCyc + 1);
    for i = 1:height(info)
        pc = cyc(cyc.POS_ID == info.POS_ID(i) & cyc.TRACK_ID == info.TRACK_ID(i), :);
        if isempty(pc), continue; end
        peakTime = [pc.START_FRAME; pc.END_FRAME(end)]' * dataSet.FrameToMin;
        ptm(i, 1:numel(peakTime)) = peakTime;
    end
    plMat = diff(ptm, 1, 2);   % column c = period of cycle c
end

function [x, y] = startDurationPairs(dataSet)
%STARTDURATIONPAIRS  Per-cycle (start time, duration) pairs, pooled over droplets.
%   x = cycle start time (min), y = that cycle's duration (min). NaNs dropped.
    info = dataSet.info(dataSet.info.IGNORED == 0, :);
    cyc  = dataSet.cycle(dataSet.cycle.IGNORED == 0, :);
    x = []; y = [];
    for i = 1:height(info)
        pc = cyc(cyc.POS_ID == info.POS_ID(i) & cyc.TRACK_ID == info.TRACK_ID(i), :);
        if isempty(pc), continue; end
        peakTime = [pc.START_FRAME; pc.END_FRAME(end)]' * dataSet.FrameToMin;
        x = [x, peakTime(1:end-1)];   %#ok<AGROW>  start time of each cycle
        y = [y, diff(peakTime)];      %#ok<AGROW>  duration of each cycle
    end
    x = x(:); y = y(:);
    ok = ~isnan(x) & ~isnan(y);
    x = x(ok); y = y(ok);
end

function f = localDurationStartTimeNucPM(nucSet, cytSet, spec)
%LOCALDURATIONSTARTTIMENUCPM  Panel C: duration vs start time, Nuc(+) vs Nuc(-).
%   Nuc(+) filled, Nuc(-) open, both semi-transparent. Each group gets a LOWESS
%   trend plus a +/-1 local-SD spread band, so the figure shows BOTH that the
%   period lengthens earlier AND that its cycle-to-cycle spread widens earlier in
%   Nuc(+) than in Nuc(-).
    [xN, yN] = startDurationPairs(nucSet);
    [xC, yC] = startDurationPairs(cytSet);

    f  = figure("Units", "centimeters", "Position", [2, 2, 6, 5]);
    ax = gca; hold(ax, "on");

    % -- scatter: Nuc(-) open behind, Nuc(+) filled in front --
    scatter(ax, xC, yC, 10, spec.colRed, "o", "MarkerEdgeAlpha", 0.30, ...
        "LineWidth", 0.5, "HandleVisibility", "off");
    scatter(ax, xN, yN, 10, spec.colBlue, "filled", "MarkerFaceAlpha", 0.30, ...
        "HandleVisibility", "off");

    % -- trend + local-SD band (Nuc- first so Nuc+ sits on top) --
    hC = trendBand(ax, xC, yC, spec.colRed);
    hN = trendBand(ax, xN, yN, spec.colBlue);

    xlabel(ax, "Cycle start time (min)");
    ylabel(ax, "Cycle duration (min)");
    legend(ax, [hN, hC], {"Nuc(+)", "Nuc(-)"}, "Location", "northwest", "Box", "off");
    set(ax, "XGrid", "off", "YGrid", "on");
    applyAxSpec(ax, spec);
end

function hLine = trendBand(ax, x, y, color)
%TRENDBAND  LOWESS trend + shaded +/-1 local-SD band for one group; returns the
%   trend line handle (for the legend). Local SD = moving std of residuals about
%   the trend over a window of ~25% of the points, so the band widens where the
%   cycle-to-cycle scatter grows.
    hLine = [];
    if numel(x) < 5, return; end
    [xs, si] = sort(x); ys = y(si);
    yhat  = malowess(xs, ys, "Span", 0.30);
    w     = max(15, round(0.25 * numel(xs)));
    locSD = movstd(ys - yhat, w, "omitnan");
    up = yhat + locSD; lo = yhat - locSD;
    fill(ax, [xs; flipud(xs)], [up; flipud(lo)], color, ...
        "FaceAlpha", 0.15, "EdgeColor", "none", "HandleVisibility", "off");
    plot(ax, xs, yhat, "-", "Color", [1 1 1 0.75], "LineWidth", 5, "HandleVisibility", "off");
    hLine = plot(ax, xs, yhat, "-", "Color", color, "LineWidth", 2);
end

function drops = pooledDroplets(nucInfo, cytInfo)
%POOLEDDROPLETS  Kept droplets from BOTH curations, deduped -> one droplet table.
%   Nuc(+) (nucInfo) and Nuc(-) (cytInfo) are disjoint IGNORED==0 subsets of the
%   same droplet universe; concatenate then unique on (POS_ID,TRACK_ID) so a
%   droplet that somehow survived both curations is counted once.
    cols  = {'POS_ID', 'TRACK_ID', 'MEDIAN_DIAMETER', 'SPERM_COUNT'};  % common subset
    keep  = [nucInfo(nucInfo.IGNORED == 0, cols); cytInfo(cytInfo.IGNORED == 0, cols)];
    [~, u] = unique(keep(:, {'POS_ID', 'TRACK_ID'}), "rows", "stable");
    drops = keep(u, :);
end

function f = localDiameterHist(drops, spec)
%LOCALDIAMETERHIST  Panel A1: droplet-diameter histogram, all droplets pooled (1:3).
    f  = figure("Units", "centimeters", "Position", [2, 2, 7.5, 2.5]);
    ax = gca;
    histogram(ax, drops.MEDIAN_DIAMETER, 60:10:220, ...
        "FaceColor", spec.colBlue, "EdgeColor", "none", "FaceAlpha", 0.9);
    xlabel(ax, "Droplet diameter (\mum)");
    ylabel(ax, "Droplet count");
    applyAxSpec(ax, spec);
    pbaspect(ax, [3, 1, 1]);   % histogram aspect (vertical:horizontal) = 1:3
end

function f = localSpermCountHist(drops, spec)
%LOCALSPERMCOUNTHIST  Panel A2: sperm-count composition, all droplets pooled (1:3).
    sc = drops.SPERM_COUNT;
    sc(isnan(sc)) = 0;
    cats   = 0:max(3, max(sc));
    counts = arrayfun(@(k) sum(sc == k), cats);
    f  = figure("Units", "centimeters", "Position", [2, 2, 7.5, 2.5]);
    ax = gca;
    bar(ax, cats, counts, 0.7, "FaceColor", spec.colBlue, "EdgeColor", "none");
    xlabel(ax, "Sperm count / droplet");
    ylabel(ax, "Droplet count");
    xticks(ax, cats);
    applyAxSpec(ax, spec);
    pbaspect(ax, [3, 1, 1]);   % histogram aspect (vertical:horizontal) = 1:3
end

function f = localPeriodByCycleNucPM(nucSet, cytSet, spec)
%LOCALPERIODBYCYCLENUCPM  Panel D: period vs cycle number, Nuc(+) vs Nuc(-).
%   Two swarms side by side within each cycle number; Nuc(+) blue, Nuc(-) red.
    plN = periodMatrix(nucSet);
    plC = periodMatrix(cytSet);
    maxCyc = max(size(plN, 2), size(plC, 2));

    f  = figure("Units", "centimeters", "Position", [2, 2, maxCyc + 1, 5]);
    ax = gca; hold(ax, "on");
    off = 0.18;   % horizontal offset separating the two groups within a cycle
    hN = scatterCol(ax, plN, -off, 6, spec.colBlue);
    hC = scatterCol(ax, plC, +off, 6, spec.colRed);
    xlabel(ax, "Cycle Number");
    ylabel(ax, "Period length (min)");
    legend(ax, [hN, hC], {"Nuc(+)", "Nuc(-)"}, "Location", "northwest", "Box", "off");
    set(ax, "XGrid", "off", "YGrid", "on");
    xlim(ax, [0.5, maxCyc + 0.5]);
    applyAxSpec(ax, spec);
end

function h = scatterCol(ax, plMat, xOffset, msize, color)
%SCATTERCOL  Swarm one period matrix at cycle-number x-positions (with an offset).
    x = []; y = [];
    for c = 1:size(plMat, 2)
        col = plMat(:, c);
        x = [x, (c + xOffset) * ones(1, numel(col))]; %#ok<AGROW>
        y = [y, col'];                                %#ok<AGROW>
    end
    h = swarmchart(ax, x, y, msize, color, "filled", "MarkerFaceAlpha", 0.7);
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
    close(f);
end
