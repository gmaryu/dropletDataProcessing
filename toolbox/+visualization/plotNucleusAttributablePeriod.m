function fig = plotNucleusAttributablePeriod(mainRes, insetRes, opts)
%PLOTNUCLEUSATTRIBUTABLEPERIOD  One-panel summary: the period added by the nucleus
% grows with cycle-start N/C in the same way whether Chk1 is active or inhibited.
%
% Main axes: mainRes (e.g. 20240926), cycles as faint points (high arm filled, low
% arm open), per-arm LOWESS of the nucleus-attributable period dP vs start N/C with
% 95% droplet-bootstrap bands, y = 0 (no nuclear contribution). Inset (upper left):
% insetRes (e.g. the 20250613 replicate), curves + bands only.
% Both come from postprocessing.nucleusAttributablePeriod. Overlapping curves = the
% N/C -> period dependence is unchanged by Chk1 inhibition; the nucleus-independent
% Chk1 effect (A) has been removed by subtracting each arm's own Nuc(-) baseline.
%
% COLOUR MODES (opts.colorBy):
%   "arm"   (default) points and curves coloured by arm (blue control / red CHIR).
%   "phase" points coloured by Cdk1 phase (P1 grey, P2 orange, P3 purple; needs a
%           Phase column in .cycles), arm = filled (high) / open (low) markers,
%           curves black solid (high) / dashed (low). Shows where each phase sits.
%
% INPUTS
%   mainRes, insetRes : nucleusAttributablePeriod outputs (insetRes may be []).
%   opts (name-value)
%     .spec       : cfg.figSpec (fonts, colours). default visualization.plotFiguresPreamble
%     .labels     : 1x2 legend labels [high low]. default the result's condNames
%     .mainTitle, .insetTitle : strings. default ""
%     .mainNote, .insetNote   : text lines drawn in each axes (e.g. B1 / A). default ""
%     .figSizeCm  : [w h]. default [8.5 7]
%     .saveDir, .stem : if saveDir set, saves <stem>.pdf/.png/.fig. stem default "nc_period_collapse"
%
% OUTPUT
%   fig : figure handle.

arguments
    mainRes struct
    insetRes = []
    opts.spec = []
    opts.labels string = strings(0)
    opts.mainTitle string = ""
    opts.insetTitle string = ""
    opts.mainNote string = ""
    opts.insetNote string = ""
    opts.figSizeCm (1,2) double = [8.5 7]
    opts.colorBy (1,1) string {mustBeMember(opts.colorBy, ["arm","phase"])} = "arm"
    opts.phaseColors (3,3) double = [0.55 0.55 0.55; 0.90 0.55 0.10; 0.50 0.20 0.65]
    opts.saveDir string = ""
    opts.stem string = "nc_period_collapse"
end
spec = opts.spec;
if isempty(spec)
    visualization.plotFiguresPreamble; spec = customFigSpec;
end
if isempty(opts.labels), opts.labels = mainRes.condNames; end
colH = spec.colBlue; colL = spec.colRed;
fsTick = 6; fsLab = 7; fsSmall = 5;
byPhase = opts.colorBy == "phase";
if byPhase
    sty = struct("colH",[0 0 0], "colL",[0 0 0], "lsH","-", "lsL","--", "bandH",[0.5 0.5 0.5], "bandL",[0.5 0.5 0.5]);
    topMargin = 1.25;                                   % 3-row legend
else
    sty = struct("colH",colH, "colL",colL, "lsH","-", "lsL","-", "bandH",colH, "bandL",colL);
    topMargin = 0.70;
end

fig = figure("Color","w", "Units","centimeters", "Position",[2 2 opts.figSizeCm], ...
    "PaperUnits","centimeters", "PaperSize",opts.figSizeCm);

% ---- main axes ---------------------------------------------------------------
W = opts.figSizeCm(1); H = opts.figSizeCm(2);
axPos = [1.35 1.05 W-1.65 H-1.05-topMargin];
ax = axes(fig, "Units","centimeters", "Position",axPos);
hold(ax,"on");
C = mainRes.cycles; hn = mainRes.condNames;
mH = C.Condition==hn(1); mL = C.Condition==hn(2);
hP = gobjects(0);
if byPhase
    assert(ismember("Phase", string(C.Properties.VariableNames)), ...
        "colorBy=""phase"" needs a Phase column in the result's cycles (re-run paper07).");
    un = ~ismember(C.Phase, 1:3);                       % unclassified: faint grey
    scatter(ax, 10.^C.logNC(mH & un), C.dP(mH & un), 2.5, [0.8 0.8 0.8], "filled", "HandleVisibility","off");
    scatter(ax, 10.^C.logNC(mL & un), C.dP(mL & un), 2.5, [0.8 0.8 0.8], "LineWidth",0.3, "HandleVisibility","off");
    for ph = 1:3
        pc = opts.phaseColors(ph,:); m = C.Phase==ph;
        scatter(ax, 10.^C.logNC(mH & m), C.dP(mH & m), 4, pc, "filled", "MarkerFaceAlpha",0.55, ...
            "MarkerEdgeColor","none", "HandleVisibility","off");
        scatter(ax, 10.^C.logNC(mL & m), C.dP(mL & m), 4.5, pc, "MarkerEdgeAlpha",0.75, "LineWidth",0.35, ...
            "HandleVisibility","off");
        hP(ph) = scatter(ax, NaN, NaN, 8, pc, "filled");  % legend key only
    end
else
    scatter(ax, 10.^C.logNC(mH), C.dP(mH), 3, colH, "filled", "MarkerFaceAlpha",0.25, ...
        "MarkerEdgeColor","none", "HandleVisibility","off");
    scatter(ax, 10.^C.logNC(mL), C.dP(mL), 3.5, colL, "MarkerEdgeAlpha",0.35, "LineWidth",0.3, ...
        "HandleVisibility","off");
end
[hH, hL] = drawCurves(ax, mainRes.curves, sty, 1.1);
yline(ax, 0, "--", "Color",[0.45 0.45 0.45], "LineWidth",0.5, "HandleVisibility","off");
set(ax, "XScale","log", "FontSize",fsTick, "TickDir","out", "TickLength",[0.015 0.03], ...
    "Box","off", "LineWidth",0.5, "XColor","k", "YColor","k");
yAll = C.dP(isfinite(C.dP));
ylim(ax, [min(-15, prctile(yAll,0.5)), prctile(yAll,99.5)*1.05]);
xlim(ax, 10.^[min(C.logNC) max(C.logNC)] .* [0.7 1.4]);
xlabel(ax, "Cycle-start N/C volume ratio", "FontSize",fsLab);
ylabel(ax, {"Period added by the nucleus (min)", "P_{Nuc+} - P_{Nuc-}  (same arm, same time)"}, "FontSize",fsLab);
if strlength(opts.mainTitle) > 0, title(ax, opts.mainTitle, "FontSize",fsLab, "FontWeight","normal"); end
% legend placed explicitly in the reserved top margin ("northoutside" re-lays the
% axes out lazily, which pushed the inset over a multi-row legend)
if byPhase
    lg = legend(ax, [hH hL hP], [opts.labels, "P1", "P2", "P3"], "Location","none", ...
        "Orientation","horizontal", "NumColumns",2, "Box","off", "FontSize",fsTick);
    lg.ItemTokenSize = [18 6];                          % long enough to show the dashes
else
    lg = legend(ax, [hH hL], opts.labels, "Location","none", "Orientation","horizontal", ...
        "Box","off", "FontSize",fsTick);
    lg.ItemTokenSize = [10 6];
end
lg.Units = "centimeters";
lp = lg.Position;
lg.Position = [max(0.1, (W - lp(3))/2), H - lp(4) - 0.08, lp(3), lp(4)];
ax.Position = axPos;
if byPhase   % marker key in the free slot right of "P3" (third legend row)
    lp = lg.Position;
    annotation(fig, "textbox", [(lp(1) + 0.5*lp(3))/W, lp(2)/H, 0.5*lp(3)/W, (lp(4)/3)/H], ...
        "String","filled = control, open = CHIR", "EdgeColor","none", "FontSize",fsTick, ...
        "VerticalAlignment","middle", "Margin",0);
end
if any(strlength(opts.mainNote) > 0)
    % empty region below the inset (low N/C, dP well above the low-N/C points)
    noteY = 0.25; if byPhase, noteY = 0.20; end
    text(ax, 0.03, noteY, opts.mainNote, "Units","normalized", "HorizontalAlignment","left", ...
        "VerticalAlignment","bottom", "FontSize",fsSmall, "Color",[0.2 0.2 0.2]);
end

% ---- inset (upper left, inside the main axes) --------------------------------
if ~isempty(insetRes)
    p = axPos;
    axi = axes(fig, "Units","centimeters", ...
        "Position",[p(1)+0.75, p(2)+p(4)*0.47, p(3)*0.42, p(4)*0.40]);
    hold(axi,"on");
    drawCurves(axi, insetRes.curves, sty, 0.9);
    yline(axi, 0, "--", "Color",[0.45 0.45 0.45], "LineWidth",0.4);
    set(axi, "XScale","log", "FontSize",fsSmall, "TickDir","out", "TickLength",[0.03 0.05], ...
        "Box","on", "LineWidth",0.4, "XColor","k", "YColor","k", "Color","w");
    xr = insetRes.curves.xGrid; xlim(axi, 10.^[min(xr) max(xr)] .* [0.8 1.25]);
    band = [insetRes.curves.f_high_lo insetRes.curves.f_high_hi insetRes.curves.f_low_lo insetRes.curves.f_low_hi];
    band = band(isfinite(band));
    if ~isempty(band), ylim(axi, [min(-10, min(band)), max(band)*1.08]); end
    axi.XAxis.MinorTickValues = [];
    % label + note INSIDE the box (upper left, where the curves are still flat)
    lines = [opts.insetTitle; opts.insetNote(:)];
    lines = lines(strlength(lines) > 0);
    if ~isempty(lines)
        text(axi, 0.04, 0.96, lines, "Units","normalized", "HorizontalAlignment","left", ...
            "VerticalAlignment","top", "FontSize",fsSmall-0.5, "Color",[0.2 0.2 0.2]);
    end
end

% ---- save ------------------------------------------------------------------------
if strlength(opts.saveDir) > 0
    if ~isfolder(opts.saveDir), mkdir(opts.saveDir); end
    base = fullfile(opts.saveDir, opts.stem);
    fig.Renderer = "painters";
    exportgraphics(fig, base + ".pdf", "ContentType","vector");
    exportgraphics(fig, base + ".png", "Resolution",300);
    fig.Visible = "on";
    savefig(fig, base + ".fig");
    fprintf("saved to %s\n", opts.saveDir);
end
end

% =====================================================================
function [hH, hL] = drawCurves(ax, cv, sty, lw)
    x = 10.^cv.xGrid;
    band(ax, x, cv.f_low_lo,  cv.f_low_hi,  sty.bandL);
    band(ax, x, cv.f_high_lo, cv.f_high_hi, sty.bandH);
    hL = plot(ax, x, cv.f_low,  sty.lsL, "Color",sty.colL, "LineWidth",lw);
    hH = plot(ax, x, cv.f_high, sty.lsH, "Color",sty.colH, "LineWidth",lw);
end

function band(ax, x, lo, hi, col)
    ok = isfinite(x) & isfinite(lo) & isfinite(hi);
    if nnz(ok) < 2, return; end
    fill(ax, [x(ok) fliplr(x(ok))], [lo(ok) fliplr(hi(ok))], col, "FaceAlpha",0.2, ...
        "EdgeColor","none", "HandleVisibility","off");
end
