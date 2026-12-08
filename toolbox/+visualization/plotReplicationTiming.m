function fig = plotReplicationTiming(R, onsetSens, opts)
%PLOTREPLICATIONTIMING  Figure for postprocessing.analyzeReplicationTiming (+ onset scope check).
%
%   fig = visualization.plotReplicationTiming(R, onsetSens, "saveDir", d)
%
%   (a) cycle duration per phase, conditions side by side
%   (b,c) log2 DNA fold change vs cycle duration per condition, coloured by phase,
%         per-phase OLS line (does P2 sit ABOVE P1 at equal duration?)
%   (d) replication rate (rounds/h = log2FC / duration) per phase
%   (e) P2-P1 / P3-P1 effect on log2FC: raw vs duration- (and volume-) adjusted,
%       droplet-bootstrap 95% CI
%   (f) ON-threshold ratio (pert/ref) by phase scope of the fit (onsetSens table:
%       Scope Predictor Ratio RatioLo RatioHi BootP)

arguments
    R (1,1) struct
    onsetSens table
    opts.title (1,1) string = ""
    opts.saveDir (1,1) string = ""
    opts.fileName (1,1) string = "replication_timing_check"
end

names = R.names;
col   = [0.25 0.25 0.25; 0.80 0.15 0.20];
phCol = [0.20 0.45 0.80; 0.90 0.55 0.10; 0.75 0.20 0.25];
phases = unique(R.byPhase.Phase)';

fig = figure("Color", "w", "Position", [60 60 1320 780]);
tl = tiledlayout(fig, 2, 3, "TileSpacing", "compact", "Padding", "compact");
if strlength(opts.title) > 0, title(tl, opts.title, "Interpreter", "none"); end

% ---- (a) duration, (d) rate: grouped box per phase ---------------------------
groupedBox(nexttile(tl, 1), R, "Dur", "cycle duration (min)", "(a) cycle duration per phase", names, col, phases);

% ---- (b,c) log2FC vs duration --------------------------------------------------
for c = 1:2
    ax = nexttile(tl, 1 + c); hold(ax, "on");
    J = R.cycles{c};
    for p = phases
        m = J.Phase == p;
        if ~any(m), continue; end
        scatter(ax, J.Dur(m), J.Log2FC(m), 10, phCol(p,:), "filled", "MarkerFaceAlpha", 0.35, ...
            "DisplayName", sprintf("P%d (n=%d)", p, nnz(m)));
        if nnz(m) >= 5
            b = polyfit(log10(J.Dur(m)), J.Log2FC(m), 1);
            xg = logspace(log10(min(J.Dur(m))), log10(max(J.Dur(m))), 50);
            plot(ax, xg, polyval(b, log10(xg)), "-", "Color", phCol(p,:), "LineWidth", 1.8, "HandleVisibility", "off");
        end
    end
    yline(ax, 0, "-", "Color", [0.8 0.8 0.8], "HandleVisibility", "off");
    yline(ax, 1, ":", "Color", [0.6 0.6 0.6], "HandleVisibility", "off");
    set(ax, "XScale", "log"); ylim(ax, [-1 2]);
    xlabel(ax, "cycle duration (min)"); ylabel(ax, "log_2 DNA fold change");
    title(ax, sprintf("(%s) %s: DNA vs cycle length", char('a' + c), names(c)));
    legend(ax, "Location", "northwest", "Box", "off", "FontSize", 8);
end

groupedBox(nexttile(tl, 4), R, "Rate", "replication rate (rounds / h)", "(d) replication rate per phase", names, col, phases);

% ---- (e) phase effect raw vs adjusted -----------------------------------------
ax = nexttile(tl, 5); hold(ax, "on");
E = R.effects;
models = unique(E.Model, "stable"); contrasts = unique(E.Contrast, "stable");
mk = ["o", "s", "d"];
yy = 0; yt = []; yl = strings(0);
for q = 1:numel(contrasts)
    for c = 1:2
        yy = yy + 1; yt(end+1) = yy; yl(end+1) = contrasts(q) + " | " + names(c); %#ok<AGROW>
        for mi = 1:numel(models)
            r = E(E.Contrast == contrasts(q) & E.Condition == names(c) & E.Model == models(mi), :);
            if isempty(r), continue; end
            y = yy + (mi - 2) * 0.22;
            plot(ax, [r.CILo r.CIHi], [y y], "-", "Color", col(c,:), "LineWidth", 1.4, "HandleVisibility", "off");
            h = plot(ax, r.Coef, y, mk(mi), "MarkerFaceColor", col(c,:), "MarkerEdgeColor", col(c,:), "MarkerSize", 5);
            if q == 1 && c == 1, h.DisplayName = models(mi); h.MarkerFaceColor = [0.5 0.5 0.5]; h.MarkerEdgeColor = [0.5 0.5 0.5];
            else, h.HandleVisibility = "off"; end
        end
    end
    yy = yy + 0.6;
end
xline(ax, 0, ":", "Color", [0.5 0.5 0.5], "HandleVisibility", "off");
set(ax, "YDir", "reverse"); yticks(ax, yt); yticklabels(ax, yl); ylim(ax, [0.4 yy]);
xlabel(ax, "\Delta log_2 DNA FC vs P1");
title(ax, "(e) phase effect: raw vs adjusted");
legend(ax, "Location", "southoutside", "Orientation", "horizontal", "Box", "off", "FontSize", 8);

% ---- (f) onset threshold ratio by fit scope ------------------------------------
ax = nexttile(tl, 6); hold(ax, "on");
scopes = unique(onsetSens.Scope, "stable"); preds = unique(onsetSens.Predictor, "stable");
pc = [0.15 0.35 0.65; 0.45 0.65 0.25];
yy = 0; yt = []; yl = strings(0);
for s = 1:numel(scopes)
    for p = 1:numel(preds)
        r = onsetSens(onsetSens.Scope == scopes(s) & onsetSens.Predictor == preds(p), :);
        if isempty(r), continue; end
        yy = yy + 1; yt(end+1) = yy; %#ok<AGROW>
        yl(end+1) = sprintf("%s | %s  (p=%.2f)", scopes(s), preds(p), r.BootP); %#ok<AGROW>
        plot(ax, [r.RatioLo r.RatioHi], [yy yy], "-", "Color", pc(p,:), "LineWidth", 2);
        plot(ax, r.Ratio, yy, "o", "MarkerFaceColor", pc(p,:), "MarkerEdgeColor", pc(p,:));
    end
    yy = yy + 0.5;
end
xline(ax, 1, ":", "Color", [0.5 0.5 0.5]);
set(ax, "YDir", "reverse", "XScale", "log"); yticks(ax, yt); yticklabels(ax, yl); ylim(ax, [0.4 yy]);
xlabel(ax, "ON threshold  " + names(2) + " / " + names(1));
title(ax, "(f) replication-ON threshold shift by fit scope");

% ---- save ----------------------------------------------------------------------
if strlength(opts.saveDir) > 0
    if ~isfolder(opts.saveDir), mkdir(opts.saveDir); end
    fig.Renderer = "painters";
    base = fullfile(opts.saveDir, opts.fileName);
    exportgraphics(fig, base + ".pdf", "ContentType", "vector");
    exportgraphics(fig, base + ".png", "Resolution", 200);
    set(fig, "Visible", "on"); savefig(fig, base + ".fig"); set(fig, "Visible", "off");
end
end

% =====================================================================
function groupedBox(ax, R, var, ylab, ttl, names, col, phases)
    hold(ax, "on");
    for k = 1:numel(phases)
        for c = 1:2
            J = R.cycles{c};
            v = J.(char(var))(J.Phase == phases(k));
            if isempty(v), continue; end
            xpos = k + (c - 1.5) * 0.36;
            boxchart(ax, repmat(xpos, numel(v), 1), v, "BoxWidth", 0.3, "BoxFaceColor", col(c,:), ...
                "MarkerStyle", "none", "WhiskerLineColor", col(c,:));
            swarmchart(ax, repmat(xpos, numel(v), 1), v, 5, col(c,:), "filled", ...
                "MarkerFaceAlpha", 0.25, "XJitterWidth", 0.22);
        end
    end
    T = R.tests(R.tests.Metric == var, :);
    txt = strings(0);
    for c = 1:2
        r = T(T.Condition == names(c), :);
        txt(end+1) = sprintf("%s: P2vsP1 p=%s, P2vsP3 p=%s", names(c), fmtP(r.pP2vsP1), fmtP(r.pP2vsP3)); %#ok<AGROW>
    end
    text(ax, 0.02, 0.98, strjoin(txt, newline), "Units", "normalized", "VerticalAlignment", "top", "FontSize", 7);
    xticks(ax, 1:numel(phases)); xticklabels(ax, "P" + string(phases));
    xlim(ax, [0.4 numel(phases) + 0.6]);
    allV = [R.cycles{1}.(char(var)); R.cycles{2}.(char(var))];
    ylim(ax, [min(0, prctile(allV, 0.5)), prctile(allV, 99) * 1.25]);
    ylabel(ax, ylab); title(ax, ttl);
    h = gobjects(1,2);
    for c = 1:2, h(c) = plot(ax, NaN, NaN, "s", "MarkerFaceColor", col(c,:), "MarkerEdgeColor", "none"); end
    legend(ax, h, names, "Location", "northeast", "Box", "off", "FontSize", 8);
end

function s = fmtP(p)
    if ~isfinite(p), s = "n.a."; elseif p < 1e-3, s = sprintf("%.1e", p); else, s = sprintf("%.3f", p); end
end
