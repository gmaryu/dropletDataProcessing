function fig = plotChk1DelayMatched(matched, cycles, condNames, opts)
%PLOTCHK1DELAYMATCHED  Show the geometry correction of the Chk1 replication-delay
% interaction: the nuclear-volume imbalance that drives the selection-bias concern,
% and how the interaction survives common-support + covariate adjustment + matching.
%
% Companion to postprocessing.compareChk1DelayMatched. Three panels:
%   (1) active-group nuclear-volume distributions, control vs inhibitor, with the
%       common-support window shaded — this is where the inhibitor's extra large
%       nuclei (the selection bias) show up.
%   (2) pre-group nuclear-volume distributions, same layout (the internal control).
%   (3) forest of the interaction estimate under raw / adjusted / matched, with 95%
%       bootstrap CI and a line at 0. If the corrected estimates stay clearly > 0,
%       the replication-specific delay is not an artefact of geometry selection.
%
% INPUTS
%   matched   : the compareChk1DelayMatched output (needs .estimates, .support).
%   cycles    : the per-cycle table (compareChk1Delay .cycles) with Condition,
%               Group, NucVol.
%   condNames : condition labels (control first is conventional).
%   opts (name-value)
%     .controlName : filled/blue arm. default condNames(1)
%     .colors      : C x 3 colours. default fixed palette
%     .saveDir     : if set, saves png + pdf + fig. default ""
%
% OUTPUT
%   fig : the figure handle.

arguments
    matched struct
    cycles table
    condNames string
    opts.controlName string = ""
    opts.colors double = []
    opts.saveDir string = ""
end
if strlength(opts.controlName)==0, opts.controlName = condNames(1); end
C = numel(condNames);
if isempty(opts.colors)
    base = [0.15 0.35 0.75; 0.85 0.35 0.10; 0.30 0.60 0.30; 0.55 0.30 0.65];
    opts.colors = base(mod(0:C-1, size(base,1))+1, :);
end

G = cycles(cycles.NucVol>0, :);
G.logVol = log10(G.NucVol);
groups   = ["active","pre"];
grpTitle = ["Replication-active: nuclear-volume balance", ...
            "Pre-replication: nuclear-volume balance"];
edges = linspace(min(G.logVol), max(G.logVol), 26);

fig = figure("Color","w","Position",[70 70 1320 430]);
tl = tiledlayout(fig, 1, 3, "TileSpacing","compact","Padding","compact");
title(tl, "Chk1 replication-delay interaction — geometry-selection correction", "FontWeight","bold");

% ---- panels 1-2: nuclear-volume distributions + common support --------------
for k = 1:2
    ax = nexttile(tl, k); hold(ax,"on");
    % common-support shading (natural volume -> log10)
    sRow = matched.support(matched.support.Group==groups(k), :);
    if ~isempty(sRow) && isfinite(sRow.volLo(1)) && isfinite(sRow.volHi(1))
        xl = log10(sRow.volLo(1)); xh = log10(sRow.volHi(1));
        pth = patch(ax, [xl xh xh xl], [0 0 1 1], [0.6 0.6 0.6], ...  % rescaled to ylim below
            "FaceAlpha",0.10, "EdgeColor","none", "HandleVisibility","off");
    else
        pth = [];
    end
    legH = []; legT = strings(0,1);
    for i = 1:C
        sel = G.Group==groups(k) & G.Condition==condNames(i);
        v = G.logVol(sel);
        if isempty(v), continue; end
        h = histogram(ax, v, edges, "Normalization","pdf", ...
            "FaceColor",opts.colors(i,:), "FaceAlpha",0.35, "EdgeColor","none");
        legH(end+1) = h;                                            %#ok<AGROW>
        legT(end+1) = sprintf("%s (n=%d)", condNames(i), numel(v)); %#ok<AGROW>
    end
    xlabel(ax,"log_{10} interphase nuclear volume (\mum^3)"); ylabel(ax,"density");
    title(ax, grpTitle(k));
    if ~isempty(legH), legend(ax, legH, legT, "Location","northeast","Box","off"); end
    % stretch the common-support patch to the final ylim
    if ~isempty(pth), yl = ylim(ax); pth.YData = [yl(1) yl(1) yl(2) yl(2)]; end
end

% ---- panel 3: interaction forest (raw / adjusted / matched) -----------------
ax = nexttile(tl, 3); hold(ax,"on");
E = matched.estimates;
ypos = numel(E.Method):-1:1;                      % raw at top
xline(ax, 0, "-", "Color",[.6 .6 .6], "LineWidth",1);
for m = 1:height(E)
    y = ypos(m);
    plot(ax, [E.CILo(m) E.CIHi(m)], [y y], "-", "Color",[.25 .25 .25], "LineWidth",1.5);
    mk = "o"; if E.Method(m)=="adjusted", mk = "s"; elseif E.Method(m)=="matched", mk="d"; end
    plot(ax, E.Interaction(m), y, mk, "MarkerSize",9, "MarkerFaceColor",[0.15 0.35 0.75], ...
        "MarkerEdgeColor","k");
    text(ax, E.CIHi(m), y, sprintf("  %+.1f [%+.1f, %+.1f], p=%.3g  (n=%d)", ...
        E.Interaction(m), E.CILo(m), E.CIHi(m), E.P(m), E.N(m)), ...
        "VerticalAlignment","middle", "FontSize",9);
end
ax.YTick = flip(ypos); ax.YTickLabel = flip(E.Method);
ylim(ax, [0.5 numel(E.Method)+0.5]);
xr = [min([E.CILo;0]) max(E.CIHi)]; pad = 0.15*range(xr)+eps;
xlim(ax, [xr(1)-pad, xr(2)+pad*3]);               % room for the text
xlabel(ax, "Condition\times replication interaction (min)");
title(ax, "Interaction: control extra-long when replicating");

% ---- save -------------------------------------------------------------------
if strlength(opts.saveDir) > 0
    if ~isfolder(opts.saveDir), mkdir(opts.saveDir); end
    fig.Renderer = "painters";
    exportgraphics(fig, fullfile(opts.saveDir,"chk1_delay_geometry_corrected.pdf"), "ContentType","vector");
    exportgraphics(fig, fullfile(opts.saveDir,"chk1_delay_geometry_corrected.png"), "Resolution",200);
    fig.Visible = "on";
    savefig(fig, fullfile(opts.saveDir,"chk1_delay_geometry_corrected.fig"));
    fprintf("saved to %s\n", opts.saveDir);
end
end
