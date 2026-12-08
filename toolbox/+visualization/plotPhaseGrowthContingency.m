function out = plotPhaseGrowthContingency(phaseTbl, Ts, nucDatas, dataSets, batchNames, opts)
%PLOTPHASEGROWTHCONTINGENCY  Cross-tabulate supervised Cdk1 phase (P2/P3) against
% within-cycle interphase growth mode (Continuous vs Plateau) for BOTH nuclear
% size and DNA intensity, as two 2x2 contingency tables.
%
% Stage-B (post-hoc) analysis. The growth slopes are NOT classifier features:
% the phase labels come from the Cdk1-waveform-only classifier, and this function
% only asks whether P3 cycles have additionally stopped growing / replicating. It
% mirrors how runPhaseClassification attaches N/C ratio, period, etc. after the
% fact — never feeding them back into the phase call.
%
% NUCLEAR SIZE (always): the interphase window (trough -> interphase end, already
% found by extractShapeFeatures as InterphaseStartFrame/InterphaseEndFrame) is
% used to fit a straight line to nucData.nucVol(TraceRow, window); the slope is
% normalised by the window mean -> FRACTIONAL CHANGE PER HOUR (scale-free).
%
% DNA (opts.dnaMethod):
%   "cycleQ90Rate" (default, RECOMMENDED) - cross-cycle replication rate
%       (currentCycleQ90 - previousCycleQ90) / previousCycleQ90 / interphaseHours,
%       using the robust per-cycle Q90 columns already produced by
%       visualization.calcCycleAdditionalFeatures (DNA_CURRENT/PREV_Q90_FOR_FC).
%       Q90 captures the cycle's DNA high-water mark wherever it occurs, so it is
%       robust to mid-cycle intensity peaks (imaging / chromosome-packing
%       artifacts) that corrupt a within-interphase start->end fit. The first
%       cycle of each droplet has no previous cycle -> NaN (dropped).
%   "interphaseFit" - legacy within-interphase linear fit of
%       dataSet.timeSeries.SUM_SPERM_HOECHST_INT, normalised like nucVol.
% opts.dnaNormalize sets the cycleQ90Rate scale: "fractional" (default),
% "log2" (~replication rounds/hr), or "absolute" (a.u./hr).
%
% A cycle is "Continuous" if its (nucVol / DNA) value exceeds the fixed near-zero
% threshold nucVolTau / dnaTau, otherwise "Plateau" (dnaTau~0.15 works well for
% cycleQ90Rate on the test data).
%
% INPUTS
%   phaseTbl   : table of labelled cycles. Must contain the join keys
%                (BatchName, DropletID, CycleInDroplet) and a phase column
%                (default "PhasePred"; "PhaseGMM"/"Phase" also accepted).
%   Ts         : cell array of extractShapeFeatures output tables, one per batch,
%                aligned with batchNames. Supplies the interphase window frames
%                and Position/Droplet/TraceRow per cycle.
%   nucDatas   : cell array of the matrix-form nucData structs (need .nucVol),
%                aligned with batchNames.
%   dataSets   : cell array of dataSet structs (need .timeSeries with POS_ID,
%                TRACK_ID, FRAME, SUM_SPERM_HOECHST_INT, and .FrameToMin),
%                aligned with batchNames.
%   batchNames : string array of batch labels matching phaseTbl.BatchName.
%   opts (name-value)
%     .phaseCol      : phase column in phaseTbl. default "PhasePred"
%     .nucVolTau     : nuclear-size threshold, fractional growth / hour. default 0
%     .dnaTau        : DNA threshold, fractional growth / hour. default 0
%     .minPoints     : min valid window points to fit a slope. default 4
%     .phasesToShow  : phases that form the table rows. default [2 3]
%     .dnaField      : per-frame DNA column. default "SUM_SPERM_HOECHST_INT"
%     .plot          : draw the figure. default true
%     .saveDir       : if set, saves figure (png+fig) and the annotated CSV
%
% OUTPUT struct
%   .cycleTable  : phaseTbl joined with NucVolSlope, DNASlope (frac/hour),
%                  NucVolGrowth, DNAGrowth ("Continuous"/"Plateau"), and Phase
%   .nucVol / .dna : each a struct with .counts (2x2 double, rows=phasesToShow,
%                  cols=[Continuous Plateau]), .rowLabels, .colLabels, and a
%                  Fisher exact p-value .pFisher (2x2 only)
%   .fig         : figure handle (if plotted)
%
% USAGE
%   % Ts/nucDatas/dataSets built the same way you built them for the classifier:
%   %   Ts{b} = postprocessing.extractShapeFeatures(nucData{b}, dataSet{b}, traceInfo{b}, refPath{b});
%   % phaseTbl = the combined output of runPhaseClassifierSupervised / applyPhaseClassifier
%   out = visualization.plotPhaseGrowthContingency(phaseTbl, Ts, nucDatas, dataSets, batchNames);

arguments
    phaseTbl table
    Ts cell
    nucDatas cell
    dataSets cell
    batchNames string
    opts.phaseCol (1,1) string = "PhasePred"
    opts.nucVolTau (1,1) double = 0
    opts.dnaTau (1,1) double = 0
    opts.minPoints (1,1) double = 4
    opts.phasesToShow (1,:) double = [2 3]
    opts.dnaField (1,1) string = "SUM_SPERM_HOECHST_INT"
    opts.dnaMethod (1,1) string {mustBeMember(opts.dnaMethod,["cycleQ90Rate","interphaseFit"])} = "cycleQ90Rate"
    opts.dnaNormalize (1,1) string {mustBeMember(opts.dnaNormalize,["fractional","log2","absolute"])} = "fractional"
    opts.plot (1,1) logical = true
    opts.saveDir string = ""
end

nB = numel(Ts);
assert(numel(nucDatas) == nB && numel(dataSets) == nB && numel(batchNames) == nB, ...
    "Ts, nucDatas, dataSets and batchNames must all have the same length.");

% ---- resolve the phase column ----
vn = string(phaseTbl.Properties.VariableNames);
phaseCol = opts.phaseCol;
if ~ismember(phaseCol, vn)
    alt = ["PhasePred","PhaseGMM","Phase"];
    hit = alt(ismember(alt, vn));
    assert(~isempty(hit), "phaseTbl has none of the phase columns: %s", strjoin([phaseCol alt], ", "));
    phaseCol = hit(1);
    fprintf("plotPhaseGrowthContingency: phase column '%s' not found, using '%s'.\n", opts.phaseCol, phaseCol);
end
for k = ["BatchName","DropletID","CycleInDroplet"]
    assert(ismember(k, vn), "phaseTbl must contain the join key '%s'.", k);
end

% ---- per-cycle interphase slopes, batch by batch ----
slopeRows = cell(nB,1);
for b = 1:nB
    slopeRows{b} = batchSlopes(Ts{b}, nucDatas{b}, dataSets{b}, string(batchNames(b)), ...
        opts.minPoints, opts.dnaField, opts.dnaMethod, opts.dnaNormalize);
end
slopeTbl = vertcat(slopeRows{:});
fprintf("plotPhaseGrowthContingency: computed slopes for %d cycles (%d with nucVol, %d with DNA).\n", ...
    height(slopeTbl), sum(~isnan(slopeTbl.NucVolSlope)), sum(~isnan(slopeTbl.DNASlope)));

% ---- join slopes onto the phase-labelled cycles ----
P = phaseTbl;
P.BatchName      = string(P.BatchName);
P.DropletID      = string(P.DropletID);
P.CycleInDroplet = double(P.CycleInDroplet);
P.Phase          = double(P.(char(phaseCol)));

J = outerjoin(P, slopeTbl, ...
    "Keys", ["BatchName","DropletID","CycleInDroplet"], ...
    "MergeKeys", true, "Type", "left");

% Guard against a silent all-NaN join: if the BatchName labels in phaseTbl do
% not match the batchNames passed here, every slope maps to a phase row as NaN
% and both tables come out empty. Detect that and, for a single batch, retry the
% join on DropletID+CycleInDroplet only (BatchName is redundant then anyway).
if ~any(~isnan(J.NucVolSlope)) && ~isempty(slopeTbl)
    phaseBN = unique(P.BatchName); slopeBN = unique(slopeTbl.BatchName);
    if isscalar(slopeBN)
        warning("plotPhaseGrowthContingency:batchNameMismatch", ...
            "No cycles joined by BatchName (phaseTbl has {%s}, batchNames has {%s}). Retrying on DropletID+CycleInDroplet only. Pass batchNames that match phaseTbl.BatchName to silence this.", ...
            strjoin(cellstr(phaseBN), ", "), strjoin(cellstr(slopeBN), ", "));
        J = outerjoin(P, removevars(slopeTbl, "BatchName"), ...
            "Keys", ["DropletID","CycleInDroplet"], ...
            "MergeKeys", true, "Type", "left");
    end
end

% ---- classify growth mode (fixed near-zero threshold) ----
J.NucVolGrowth = growthLabel(J.NucVolSlope, opts.nucVolTau);
J.DNAGrowth    = growthLabel(J.DNASlope,    opts.dnaTau);

% ---- build the two 2x2 contingency tables ----
rowLabels = "P" + string(opts.phasesToShow);
colLabels = ["Continuous","Plateau"];
nucVol = contingency(J, "NucVolGrowth", opts.phasesToShow, colLabels, rowLabels);
dna    = contingency(J, "DNAGrowth",    opts.phasesToShow, colLabels, rowLabels);

out = struct("cycleTable", J, "nucVol", nucVol, "dna", dna, ...
    "phaseCol", phaseCol, "nucVolTau", opts.nucVolTau, "dnaTau", opts.dnaTau);

% ---- report ----
fprintf("\n== Nuclear size (nucVol) | tau=%.3g frac/hr | Fisher p=%.3g ==\n", opts.nucVolTau, nucVol.pFisher);
disp(array2table(nucVol.counts, "RowNames", cellstr(rowLabels), "VariableNames", cellstr(colLabels)));
fprintf("== DNA intensity | tau=%.3g frac/hr | Fisher p=%.3g ==\n", opts.dnaTau, dna.pFisher);
disp(array2table(dna.counts, "RowNames", cellstr(rowLabels), "VariableNames", cellstr(colLabels)));

% ---- plot ----
if opts.plot
    out.fig = drawFigure(nucVol, dna, J, opts);
end

% ---- save ----
if strlength(opts.saveDir) > 0
    if ~exist(opts.saveDir, "dir"), mkdir(opts.saveDir); end
    writetable(J, fullfile(opts.saveDir, "phase_growth_contingency_cycles.csv"));
    if opts.plot && isfield(out, "fig")
        out.fig.Renderer = "painters";                             % vector renderer (opengl would rasterise)
        exportgraphics(out.fig, fullfile(opts.saveDir, "phase_growth_contingency.pdf"), "ContentType","vector");  % Illustrator-editable master
        exportgraphics(out.fig, fullfile(opts.saveDir, "phase_growth_contingency.png"), "Resolution", 200);       % raster preview
        savefig(out.fig, fullfile(opts.saveDir, "phase_growth_contingency.fig"));
    end
    fprintf("saved to %s\n", opts.saveDir);
end
end

% =====================================================================
function S = batchSlopes(T, nucData, dataSet, batchName, minPoints, dnaField, dnaMethod, dnaNormalize)
% Per-cycle growth slopes for one batch. Returns a table keyed by
% BatchName/DropletID/CycleInDroplet with NucVolSlope (interphase linear fit,
% fractional change per hour) and DNASlope (see dnaMethod).
    tvn = string(T.Properties.VariableNames);
    need = ["Position","Droplet","CycleInDroplet","DropletID","TraceRow", ...
            "InterphaseStartFrame","InterphaseEndFrame","IsValidCycle"];
    miss = need(~ismember(need, tvn));
    assert(isempty(miss), "%s: Ts table missing column(s): %s", batchName, strjoin(miss, ", "));

    nucVolMat = nucData.nucVol;
    nCols = size(nucVolMat, 2);
    frameToMin = dataSet.FrameToMin;

    ts = dataSet.timeSeries;
    hasDNAts = ismember(dnaField, string(ts.Properties.VariableNames));

    n = height(T);
    nucSlope = nan(n,1);
    dnaSlope = nan(n,1);

    % --- DNA (cross-cycle Q90 rate): computed vectorised from dataSet.cycle,
    %     then mapped onto the Ts cycles by Position/Droplet/CycleInDroplet ---
    if dnaMethod == "cycleQ90Rate"
        dnaSlope = dnaCycleQ90Rate(T, dataSet, batchName, dnaNormalize);
    elseif ~hasDNAts
        warning("plotPhaseGrowthContingency:noDNA", ...
            "%s: dataSet.timeSeries has no '%s' column; DNA slopes will be NaN.", batchName, dnaField);
    end

    for c = 1:n
        if ~T.IsValidCycle(c), continue; end
        row  = T.TraceRow(c);
        f0   = T.InterphaseStartFrame(c);
        f1   = T.InterphaseEndFrame(c);
        if any(isnan([row f0 f1])), continue; end
        row = round(row); f0 = round(f0); f1 = round(f1);
        if f1 < f0, continue; end

        % --- nuclear volume slope (matrix columns == frame indices) ---
        c0 = max(1, f0); c1 = min(nCols, f1);
        if c1 >= c0 && row >= 1 && row <= size(nucVolMat,1)
            cols = c0:c1;
            y = double(nucVolMat(row, cols));
            t = double(cols) * frameToMin;      % minutes
            nucSlope(c) = normSlopePerHour(t, y, minPoints);
        end

        % --- DNA intensity slope, within-interphase linear fit (legacy) ---
        % nucVol matrix column k corresponds to timeSeries FRAME (k-1) (verified:
        % nucVol(:,k) == NUC_VOLUMEUM3 at FRAME k-1 exactly), so shift the window
        % by -1 to select the SAME physical frames as the nuclear-size window.
        if dnaMethod == "interphaseFit" && hasDNAts
            sel = ts.POS_ID == T.Position(c) & ts.TRACK_ID == T.Droplet(c) & ...
                  ts.FRAME >= f0 - 1 & ts.FRAME <= f1 - 1;
            if any(sel)
                yd = double(ts.(char(dnaField))(sel));
                td = double(ts.FRAME(sel)) * frameToMin;
                dnaSlope(c) = normSlopePerHour(td, yd, minPoints);
            end
        end
    end

    S = table();
    S.BatchName      = repmat(batchName, n, 1);
    S.DropletID      = string(T.DropletID);
    S.CycleInDroplet = double(T.CycleInDroplet);
    S.NucVolSlope    = nucSlope;
    S.DNASlope       = dnaSlope;
end

% =====================================================================
function s = normSlopePerHour(t, y, minPoints)
% Linear-fit slope normalised by the window mean, in fractional change per hour.
    valid = ~isnan(t) & ~isnan(y);
    if sum(valid) < minPoints
        s = NaN; return;
    end
    t = t(valid); y = y(valid);
    m = mean(y);
    if m == 0 || ~isfinite(m)
        s = NaN; return;
    end
    p = polyfit(t, y, 1);       % y = p(1)*t + p(2), t in minutes
    s = p(1) / m * 60;          % (units of y per minute) / mean -> fraction per hour
end

% =====================================================================
function dnaSlope = dnaCycleQ90Rate(T, dataSet, batchName, dnaNormalize)
% Cross-cycle DNA replication rate: (currentQ90 - previousQ90) over the cycle's
% interphase length, using per-cycle Q90 levels rather than a within-interphase
% fit. Q90 captures the cycle's DNA high-water mark regardless of where in the
% cycle it occurs, so it is robust to mid-cycle intensity peaks (imaging /
% chromosome-packing artifacts) that corrupt a start->end interphase slope.
% Reuses the columns already computed by visualization.calcCycleAdditionalFeatures:
%   DNA_CURRENT_Q90_FOR_FC, DNA_PREV_Q90_FOR_FC (chosen robust per-cycle Q90),
%   and the interphase window (INTERPHASE_START/END_FRAME) for the duration.
    n = height(T);
    dnaSlope = nan(n,1);
    if ~isfield(dataSet, "cycle") || ~istable(dataSet.cycle)
        warning("plotPhaseGrowthContingency:noCycle", ...
            "%s: dataSet.cycle missing; DNA cycleQ90Rate slopes will be NaN.", batchName);
        return;
    end
    c = dataSet.cycle;
    cvn = string(c.Properties.VariableNames);
    req = ["POS_ID","TRACK_ID","CYCLE_ID","DNA_CURRENT_Q90_FOR_FC","DNA_PREV_Q90_FOR_FC"];
    miss = req(~ismember(req, cvn));
    if ~isempty(miss)
        warning("plotPhaseGrowthContingency:noQ90", ...
            "%s: dataSet.cycle missing column(s): %s. Run calcCycleAdditionalFeatures, or use dnaMethod='interphaseFit'. DNA slopes will be NaN.", ...
            batchName, strjoin(miss, ", "));
        return;
    end

    frameToMin = dataSet.FrameToMin;
    curr = c.DNA_CURRENT_Q90_FOR_FC;
    prev = c.DNA_PREV_Q90_FOR_FC;

    % interphase duration (hours): prefer the cycle table's interphase window,
    % fall back to the Ts window per cycle below if unavailable.
    if all(ismember(["INTERPHASE_START_FRAME","INTERPHASE_END_FRAME"], cvn))
        interHr = (c.INTERPHASE_END_FRAME - c.INTERPHASE_START_FRAME) * frameToMin / 60;
    else
        interHr = nan(height(c),1);
    end

    rate = nan(height(c),1);
    ok = isfinite(curr) & isfinite(prev) & prev > 0 & isfinite(interHr) & interHr > 0;
    switch dnaNormalize
        case "fractional"
            rate(ok) = (curr(ok) - prev(ok)) ./ prev(ok) ./ interHr(ok);
        case "log2"
            rate(ok) = log2(curr(ok) ./ prev(ok)) ./ interHr(ok);
        case "absolute"
            rate(ok) = (curr(ok) - prev(ok)) ./ interHr(ok);
    end

    % map cycle-table rate onto the Ts rows by Position/Droplet/CycleInDroplet
    cKey = string(c.POS_ID) + "_" + string(c.TRACK_ID) + "_" + string(c.CYCLE_ID);
    tKey = string(T.Position) + "_" + string(T.Droplet) + "_" + string(T.CycleInDroplet);
    [tf, loc] = ismember(tKey, cKey);
    % fall back to the Ts interphase window when the cycle table had no duration
    if any(isnan(interHr))
        tHr = (T.InterphaseEndFrame - T.InterphaseStartFrame) * frameToMin / 60;
        for i = find(tf(:)')
            if isnan(interHr(loc(i))) && isfinite(tHr(i)) && tHr(i) > 0 && ...
               isfinite(curr(loc(i))) && isfinite(prev(loc(i))) && prev(loc(i)) > 0
                switch dnaNormalize
                    case "fractional", rate(loc(i)) = (curr(loc(i))-prev(loc(i)))/prev(loc(i))/tHr(i);
                    case "log2",       rate(loc(i)) = log2(curr(loc(i))/prev(loc(i)))/tHr(i);
                    case "absolute",   rate(loc(i)) = (curr(loc(i))-prev(loc(i)))/tHr(i);
                end
            end
        end
    end
    dnaSlope(tf) = rate(loc(tf));
end

% =====================================================================
function g = growthLabel(slope, tau)
% "Continuous" if the normalised slope exceeds the fixed near-zero threshold,
% "Plateau" if at/below it, "" (unclassified) if the slope is NaN.
    g = strings(numel(slope), 1);
    ok = ~isnan(slope);
    g(ok & slope >  tau) = "Continuous";
    g(ok & slope <= tau) = "Plateau";
end

% =====================================================================
function C = contingency(J, growthVar, phases, colLabels, rowLabels)
% 2xK contingency counts (rows = phases, cols = colLabels) + Fisher p (2x2 only).
    g = string(J.(char(growthVar)));
    ph = J.Phase;
    counts = zeros(numel(phases), numel(colLabels));
    for i = 1:numel(phases)
        for k = 1:numel(colLabels)
            counts(i,k) = sum(ph == phases(i) & g == colLabels(k));
        end
    end
    C = struct("counts", counts, "rowLabels", rowLabels, "colLabels", colLabels, "pFisher", NaN);
    if isequal(size(counts), [2 2]) && all(counts(:) >= 0)
        try
            [~, C.pFisher] = fishertest(counts);
        catch
            C.pFisher = NaN;
        end
    end
end

% =====================================================================
function fig = drawFigure(nucVol, dna, J, opts)
% Two 2x2 count tables (top) + the two slope histograms with the threshold (bottom).
    fig = figure("Color", "w", "Position", [100 100 900 640]);
    tl = tiledlayout(fig, 2, 2, "TileSpacing", "compact", "Padding", "compact");
    title(tl, "Cdk1 phase  \times  interphase growth mode", "FontWeight", "bold");

    drawTable(nexttile(tl,1), nucVol, sprintf("Nuclear size (nucVol)\nFisher p = %.3g", nucVol.pFisher));
    drawTable(nexttile(tl,2), dna,    sprintf("DNA intensity\nFisher p = %.3g", dna.pFisher));

    drawHist(nexttile(tl,3), J.NucVolSlope, J.Phase, opts.nucVolTau, opts.phasesToShow, ...
        "nucVol slope (frac/hr)");
    unitStr = "frac/hr"; if opts.dnaNormalize == "log2", unitStr = "log2/hr"; elseif opts.dnaNormalize == "absolute", unitStr = "a.u./hr"; end
    if opts.dnaMethod == "cycleQ90Rate"
        dnaLbl = sprintf("DNA cycle-Q90 rate (%s)", unitStr);
    else
        dnaLbl = sprintf("DNA interphase slope (%s)", unitStr);
    end
    drawHist(nexttile(tl,4), J.DNASlope, J.Phase, opts.dnaTau, opts.phasesToShow, dnaLbl);
end

function drawTable(ax, C, ttl)
    counts = C.counts;
    imagesc(ax, counts);
    colormap(ax, flipud(gray));
    ax.CLim = [0 max(counts(:) + eps)];
    axis(ax, "equal", "tight");
    ax.XTick = 1:numel(C.colLabels); ax.XTickLabel = cellstr(C.colLabels);
    ax.YTick = 1:numel(C.rowLabels); ax.YTickLabel = cellstr(C.rowLabels);
    ax.XAxisLocation = "top";
    title(ax, ttl, "FontWeight", "bold");
    rowSum = sum(counts, 2);
    for i = 1:size(counts,1)
        for k = 1:size(counts,2)
            frac = counts(i,k) / max(1, rowSum(i));
            shade = counts(i,k) / max(1, max(counts(:)));
            text(ax, k, i, sprintf("%d\n(%.0f%%)", counts(i,k), 100*frac), ...
                "HorizontalAlignment", "center", "VerticalAlignment", "middle", ...
                "FontSize", 12, "FontWeight", "bold", ...
                "Color", ternary(shade > 0.5, "w", "k"));
        end
    end
end

function drawHist(ax, slope, phase, tau, phases, xl)
    hold(ax, "on");
    colors = lines(numel(phases));
    valid = ~isnan(slope);
    if ~any(valid)
        text(ax, 0.5, 0.5, "no data", "Units", "normalized", "HorizontalAlignment", "center");
        return;
    end
    edges = linspace(min(slope(valid)), max(slope(valid)), 25);
    for i = 1:numel(phases)
        si = slope(valid & phase == phases(i));
        if ~isempty(si)
            histogram(ax, si, edges, "FaceColor", colors(i,:), "FaceAlpha", 0.5, ...
                "EdgeColor", "none", "DisplayName", "P" + string(phases(i)));
        end
    end
    xline(ax, tau, "r--", "LineWidth", 1.5, "DisplayName", sprintf("\\tau=%.2g", tau));
    hold(ax, "off");
    xlabel(ax, xl); ylabel(ax, "cycles");
    legend(ax, "Location", "best", "Box", "off");
end

function v = ternary(cond, a, b)
    if cond, v = a; else, v = b; end
end
