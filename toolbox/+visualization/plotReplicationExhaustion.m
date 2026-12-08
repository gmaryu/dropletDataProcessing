function fig = plotReplicationExhaustion(res, opts)
%PLOTREPLICATIONEXHAUSTION  Visualise the data-driven maternal-resource exhaustion
% cycle K estimated per arrested droplet by postprocessing.estimateReplicationExhaustion.
%
% Companion figure to the forward predReplicationLimit prediction. Four panels:
%   (1) kObs distribution: effective DNA-replication rounds achieved before arrest
%       (log2 of the DNA/cyto plateau over the t=0 value).
%   (2) Kpred distribution: the embryo cycle number at which a D-diameter embryo
%       would exhaust the maternal resource this droplet consumed. A reference line
%       at the canonical MBT cycle N shows whether arrest maps to a normal embryo.
%   (3) Droplet size vs kObs, with the FORWARD predReplicationLimit curve overlaid
%       (theoretical rounds a droplet of that diameter could sustain if it ran to
%       the embryo reference N). Points below the curve arrested early.
%   (4) Kpred vs droplet size: if the size dependence has been correctly divided
%       out, K is flat across diameter (a size-invariant resource set-point).
%
% INPUT
%   res  : struct from postprocessing.estimateReplicationExhaustion
%          (fields .droplets, .stats, .params).
%   opts (name-value)
%     .plot      draw the figure. default true
%     .saveDir   if set, saves png+fig and the per-droplet CSV. default ""
%     .colorBy   scatter colour: "SpermCount" (default) | "BatchName"
%
% OUTPUT
%   fig : figure handle (empty if opts.plot is false).

arguments
    res struct
    opts.plot (1,1) logical = true
    opts.saveDir string = ""
    opts.colorBy (1,1) string {mustBeMember(opts.colorBy,["SpermCount","BatchName"])} = "SpermCount"
end

d = res.droplets;
P = res.params;
N = P.refCycle;

fig = [];
if opts.plot && ~isempty(d)
    fig = drawFigure(d, res.stats, P, N, opts.colorBy);
end

if strlength(opts.saveDir) > 0
    if ~exist(opts.saveDir, "dir"), mkdir(opts.saveDir); end
    writetable(d, fullfile(opts.saveDir, "replication_exhaustion_droplets.csv"));
    if ~isempty(fig)
        fig.Renderer = "painters";                                 % vector renderer (opengl would rasterise)
        exportgraphics(fig, fullfile(opts.saveDir, "replication_exhaustion.pdf"), "ContentType","vector");  % Illustrator-editable master
        exportgraphics(fig, fullfile(opts.saveDir, "replication_exhaustion.png"), "Resolution", 200);       % raster preview
        savefig(fig, fullfile(opts.saveDir, "replication_exhaustion.fig"));
    end
    fprintf("saved to %s\n", opts.saveDir);
end
end

% =====================================================================
function fig = drawFigure(d, stats, P, N, colorBy)
    kObs  = d.kObs;
    Kpred = d.Kpred;
    dia   = d.Diameter;
    kFwd  = d.kForward;
    okK   = isfinite(Kpred);

    fig = figure("Color", "w", "Position", [60 60 1500 820]);
    tl = tiledlayout(fig, 2, 3, "TileSpacing", "compact", "Padding", "compact");
    title(tl, sprintf("DNA-replication limit & maternal-resource exhaustion (D = %g \\mum, N = %g, d_{rate} = %.2f)", ...
        P.embryoDiameter, N, P.dilutionRate), "FontWeight", "bold");

    % --- (V1) predicted vs observed rounds: forward-model validation ---
    axV1 = nexttile(tl,1); hold(axV1,"on");
    okOP = isfinite(kFwd) & isfinite(kObs);
    scatterColored(axV1, kFwd(okOP), kObs(okOP), d(okOP,:), colorBy);
    lo = min([kFwd(okOP); kObs(okOP)]); hi = max([kFwd(okOP); kObs(okOP)]);
    plot(axV1, [lo hi], [lo hi], "k--", "LineWidth", 1.2, "DisplayName", "y = x");
    axis(axV1, "equal"); xlim(axV1, [lo hi]); ylim(axV1, [lo hi]);
    xlabel(axV1, "Predicted rounds  k (predReplicationLimit)");
    ylabel(axV1, "Observed rounds  kObs");
    title(axV1, sprintf("Predicted vs observed  (Pearson r = %.2f, p = %.2g)", stats.corrObsPred, stats.pObsPred));
    if colorBy == "BatchName", legend(axV1, "Location", "best", "Box", "off"); end

    % --- (V2) observed rounds by sperm count: shared-resource signature ---
    axV2 = nexttile(tl,2); hold(axV2,"on");
    spermBox(axV2, d.SpermCount(okOP), kObs(okOP));
    xlabel(axV2, "Sperm count");
    ylabel(axV2, "Observed replication rounds  kObs");
    if isfinite(stats.sperm1minus2)
        dlt = sprintf(", 1\\rightarrow2 \\Delta = %.2f", stats.sperm1minus2);
    else
        dlt = "";
    end
    title(axV2, sprintf("kObs vs sperm  (Spearman \\rho = %.2f, p = %.2g%s)", ...
        stats.rhoObsVsSperm, stats.pObsVsSperm, dlt));

    % --- (1) kObs distribution ---
    ax1 = nexttile(tl,3); hold(ax1,"on");
    histogram(ax1, kObs, "BinWidth", 0.5, "FaceColor", [0.30 0.50 0.75], "EdgeColor", "w");
    xline(ax1, stats.kObsMedian, "-", sprintf("median %.2f", stats.kObsMedian), ...
        "Color", [0.15 0.30 0.55], "LineWidth", 1.5, "LabelOrientation", "horizontal");
    xlabel(ax1, "Effective replication rounds  kObs = log_2(DNACR_{P3}/DNACR_{t0})");
    ylabel(ax1, "Droplets");
    title(ax1, sprintf("Rounds achieved before arrest (n = %d)", stats.nDroplets));

    % --- (2) Kpred distribution ---
    ax2 = nexttile(tl,4); hold(ax2,"on");
    histogram(ax2, Kpred(okK), "BinWidth", 0.5, "FaceColor", [0.80 0.45 0.20], "EdgeColor", "w");
    xline(ax2, N, "--", sprintf("MBT ref N = %g", N), "Color", [0.35 0.35 0.35], ...
        "LineWidth", 1.5, "LabelOrientation", "horizontal", ...
        "LabelVerticalAlignment", "bottom", "LabelHorizontalAlignment", "right");
    xline(ax2, stats.KpredMedian, "-", sprintf("median %.2f", stats.KpredMedian), ...
        "Color", [0.55 0.25 0.10], "LineWidth", 1.5, "LabelOrientation", "horizontal", ...
        "LabelVerticalAlignment", "top", "LabelHorizontalAlignment", "left");
    xlabel(ax2, "Predicted embryo exhaustion cycle  K");
    ylabel(ax2, "Droplets");
    title(ax2, sprintf("Embryo cycle at resource exhaustion (n = %d)", stats.nValidK));

    % --- (3) diameter vs kObs, with the forward predReplicationLimit curve ---
    ax3 = nexttile(tl,5); hold(ax3,"on");
    scatterColored(ax3, dia, kObs, d, colorBy);
    % Forward theoretical rounds a droplet of diameter x could sustain (m = 1),
    % k = log2(1 + 2*d_rate*(x/D)^3*(2^N - 1)) -- the predReplicationLimit ceiling.
    xr = linspace(max(1,min(dia)*0.9), max(dia)*1.05, 200);
    kFwd1 = log2(1 + 2*P.dilutionRate*(xr/P.embryoDiameter).^3*((2.^N)-1));
    plot(ax3, xr, kFwd1, "k-", "LineWidth", 1.8, "DisplayName", sprintf("forward limit (m=1, N=%g)", N));
    xlabel(ax3, "Droplet diameter (\mum)");
    ylabel(ax3, "kObs (rounds before arrest)");
    title(ax3, "Observed rounds vs droplet size");
    legend(ax3, "Location", "best", "Box", "off");

    % --- (4) Kpred vs diameter: residual size dependence (ideal set-point flat) ---
    ax4 = nexttile(tl,6); hold(ax4,"on");
    scatterColored(ax4, dia(okK), Kpred(okK), d(okK,:), colorBy);
    yline(ax4, N, "--", sprintf("N = %g", N), "Color", [0.35 0.35 0.35], "LineWidth", 1.2);
    yline(ax4, stats.KpredMedian, "-", "median K", "Color", [0.55 0.25 0.10], "LineWidth", 1.2);
    if nnz(okK) >= 3 && numel(unique(dia(okK))) >= 2
        b = polyfit(dia(okK), Kpred(okK), 1);
        plot(ax4, xr, polyval(b, xr), "-", "Color", [0.4 0.4 0.4], "LineWidth", 1.5, "HandleVisibility","off");
    end
    xlabel(ax4, "Droplet diameter (\mum)");
    ylabel(ax4, "Predicted exhaustion cycle K");
    title(ax4, sprintf("K vs size  (Spearman \\rho = %.2f, p = %.2g)", stats.rhoKvsDia, stats.pKvsDia));
    if strlength(getLegendName(colorBy)) > 0, legend(ax4, "Location", "best", "Box", "off"); end
end

% =====================================================================
function scatterColored(ax, x, y, d, colorBy)
    if colorBy == "SpermCount"
        c = d.SpermCount;
        scatter(ax, x, y, 30, c, "filled", "MarkerFaceAlpha", 0.7, "HandleVisibility", "off");
        cb = colorbar(ax); cb.Label.String = "sperm count";
        colormap(ax, parula(max(4, numel(unique(c(isfinite(c)))))));
    else
        b = categorical(d.BatchName);
        cats = categories(b);
        cmap = lines(numel(cats));
        for i = 1:numel(cats)
            sel = b == cats{i};
            scatter(ax, x(sel), y(sel), 30, cmap(i,:), "filled", ...
                "MarkerFaceAlpha", 0.7, "DisplayName", cats{i});
        end
    end
end

function s = getLegendName(colorBy)
    if colorBy == "BatchName", s = "batch"; else, s = ""; end
end

% =====================================================================
function spermBox(ax, sperm, y)
% Box (25/50/75 + whiskers) of kObs per integer sperm count, with jittered points.
    sperm = sperm(:); y = y(:);
    ok = isfinite(sperm) & isfinite(y);
    sperm = sperm(ok); y = y(ok);
    uSC = unique(sperm);
    for i = 1:numel(uSC)
        v = y(sperm == uSC(i));
        xc = uSC(i);
        col = [0.30 0.50 0.75];
        jitter = (rand(numel(v),1)-0.5)*0.28;
        scatter(ax, xc + jitter, v, 12, col, "filled", "MarkerFaceAlpha", 0.4);
        if numel(v) >= 1
            q = prctile(v, [25 50 75]); w = 0.28;
            lo = min(v); hi = max(v);
            line(ax, [xc xc], [lo q(1)], "Color", col*0.7);       % lower whisker
            line(ax, [xc xc], [q(3) hi], "Color", col*0.7);       % upper whisker
            rectangle(ax, "Position", [xc-w q(1) 2*w max(q(3)-q(1),eps)], ...
                "EdgeColor", col*0.7, "LineWidth", 1.2);
            line(ax, [xc-w xc+w], [q(2) q(2)], "Color", [0.75 0.20 0.25], "LineWidth", 2); % median
        end
    end
    if ~isempty(uSC)
        xlim(ax, [min(uSC)-0.6, max(uSC)+0.6]);
        ax.XTick = uSC;
    end
end
