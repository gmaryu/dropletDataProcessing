function fig = plotNuclearVolumeComparison(nv, condNames, opts)
%PLOTNUCLEARVOLUMECOMPARISON  Does the Chk1 inhibitor change nuclear volume itself?
% Companion to postprocessing.compareNuclearVolume — the confounder-vs-mediator
% probe. Three panels:
%   (1) UNCONDITIONAL nuclear-volume distribution, control vs inhibitor (all cycles,
%       log axis) with medians and the start-time-adjusted volume ratio in the title.
%   (2) nuclear volume vs cycle start time, control vs inhibitor, with LOWESS trends
%       — do the volume trajectories over developmental time diverge?
%   (3) per-phase nuclear volume (swarm + median), control vs inhibitor side by side.
% If the two arms overlap in (1)-(2) and the per-phase ratios sit near 1 in (3),
% the inhibitor does not move nuclear volume => volume is a confounder, not a
% mediator, and the earlier geometry adjustment was appropriate.
%
% INPUTS
%   nv        : the compareNuclearVolume output (needs .cycles, .overall, .byPhase).
%   condNames : condition labels (control first is conventional).
%   opts (name-value)
%     .controlName : filled/blue arm. default condNames(1)
%     .colors      : C x 3 colours. default fixed palette
%     .phases      : phases in panel 3. default [1 2 3]
%     .saveDir     : if set, saves png + pdf + fig. default ""
%
% OUTPUT
%   fig : the figure handle.

arguments
    nv struct
    condNames string
    opts.controlName string = ""
    opts.colors double = []
    opts.phases (1,:) double = [1 2 3]
    opts.saveDir string = ""
end
if strlength(opts.controlName)==0, opts.controlName = condNames(1); end
C = numel(condNames);
if isempty(opts.colors)
    base = [0.15 0.35 0.75; 0.85 0.35 0.10; 0.30 0.60 0.30; 0.55 0.30 0.65];
    opts.colors = base(mod(0:C-1, size(base,1))+1, :);
end
G = nv.cycles;
G.logVol = log10(G.NucVol);

fig = figure("Color","w","Position",[70 70 1320 430]);
tl = tiledlayout(fig, 1, 3, "TileSpacing","compact","Padding","compact");
title(tl, "Is nuclear volume itself changed by the Chk1 inhibitor?", "FontWeight","bold");

% ---- panel 1: unconditional distribution ------------------------------------
ax = nexttile(tl,1); hold(ax,"on");
edges = linspace(min(G.logVol), max(G.logVol), 30);
legH=[]; legT=strings(0,1);
for i = 1:C
    v = G.logVol(G.Condition==condNames(i));
    if isempty(v), continue; end
    h = histogram(ax, v, edges, "Normalization","pdf", ...
        "FaceColor",opts.colors(i,:), "FaceAlpha",0.35, "EdgeColor","none");
    xline(ax, median(v), "--", "Color",opts.colors(i,:), "LineWidth",1.5, "HandleVisibility","off");
    legH(end+1)=h; legT(end+1)=sprintf("%s (n=%d)", condNames(i), numel(v)); %#ok<AGROW>
end
xlabel(ax,"log_{10} interphase nuclear volume (\mum^3)"); ylabel(ax,"density");
title(ax, sprintf("All cycles — adj. ratio %.2f [%.2f, %.2f], p=%.3g", ...
    nv.overall.ratioAdj, nv.overall.ratioAdjCI(1), nv.overall.ratioAdjCI(2), nv.overall.ratioAdjP));
if ~isempty(legH), legend(ax, legH, legT, "Location","northeast","Box","off"); end

% ---- panel 2: volume vs start time + LOWESS ---------------------------------
ax = nexttile(tl,2); hold(ax,"on");
for i = 1:C
    sel = G.Condition==condNames(i);
    x = G.StartTime(sel); y = G.NucVol(sel);
    ok = isfinite(x)&isfinite(y)&y>0; x=x(ok); y=y(ok);
    if isempty(x), continue; end
    col = opts.colors(i,:);
    if condNames(i)==opts.controlName
        scatter(ax, x, y, 12, col, "filled", "MarkerFaceAlpha",0.25, "MarkerEdgeColor","none");
    else
        scatter(ax, x, y, 14, col, "MarkerEdgeAlpha",0.4, "LineWidth",0.5);
    end
    [xs,ys] = lowessFit(x, log10(y), 0.5);
    if ~isempty(xs)
        plot(ax, xs, 10.^ys, "-", "Color",[1 1 1 0.8], "LineWidth",4, "HandleVisibility","off");
        plot(ax, xs, 10.^ys, "-", "Color",col, "LineWidth",2, "HandleVisibility","off");
    end
end
set(ax,"YScale","log"); grid(ax,"on"); ax.GridAlpha=0.12;
xlabel(ax,"Cycle start time (min)"); ylabel(ax,"Interphase nuclear volume (\mum^3)");
title(ax,"Volume trajectory over developmental time");

% ---- panel 3: per-phase volume, control vs inhibitor ------------------------
ax = nexttile(tl,3); hold(ax,"on");
phases = opts.phases; xt = []; xl = strings(0,1);
offs = linspace(-0.18, 0.18, C);
for pi = 1:numel(phases)
    for i = 1:C
        sel = G.Condition==condNames(i) & G.Phase==phases(pi);
        v = G.NucVol(sel); v = v(isfinite(v)&v>0);
        if isempty(v), continue; end
        xc = pi + offs(i);
        swarmchart(ax, repmat(xc,numel(v),1), v, 6, opts.colors(i,:), "filled", ...
            "MarkerFaceAlpha",0.35, "XJitterWidth",0.16);
        plot(ax, xc+[-0.08 0.08], median(v)*[1 1], "-", "Color",opts.colors(i,:)*0.6, "LineWidth",2.5);
    end
    xt(end+1)=pi; xl(end+1)="P"+phases(pi); %#ok<AGROW>
end
set(ax,"YScale","log"); ax.XTick=xt; ax.XTickLabel=xl; xlim(ax,[0.5 numel(phases)+0.5]);
grid(ax,"on"); ax.GridAlpha=0.12;
xlabel(ax,"Cdk1 phase"); ylabel(ax,"Interphase nuclear volume (\mum^3)");
title(ax, condNames(1)+" (left) vs "+strjoin(condNames(2:end),"+")+" per phase");

% ---- save -------------------------------------------------------------------
if strlength(opts.saveDir) > 0
    if ~isfolder(opts.saveDir), mkdir(opts.saveDir); end
    fig.Renderer = "painters";
    exportgraphics(fig, fullfile(opts.saveDir,"nuclear_volume_comparison.pdf"), "ContentType","vector");
    exportgraphics(fig, fullfile(opts.saveDir,"nuclear_volume_comparison.png"), "Resolution",200);
    fig.Visible = "on";
    savefig(fig, fullfile(opts.saveDir,"nuclear_volume_comparison.fig"));
    fprintf("saved to %s\n", opts.saveDir);
end
end

% =====================================================================
function [xs, ys] = lowessFit(x, y, span)
%LOWESSFIT  Tricube locally-weighted linear regression on a sorted grid (toolbox-free).
    x = x(:); y = y(:); ok = isfinite(x)&isfinite(y); x=x(ok); y=y(ok);
    n = numel(x); if n<5, xs=[]; ys=[]; return; end
    [xsrt,ord]=sort(x); ysrt=y(ord);
    k = max(3, round(span*n)); ng = min(80,n);
    xs = linspace(xsrt(1), xsrt(end), ng).'; ys = nan(ng,1);
    for i=1:ng
        [~,idx] = mink(abs(xsrt-xs(i)), k);
        xd=xsrt(idx); yd=ysrt(idx); dmax=max(abs(xd-xs(i)));
        if dmax<=0, ys(i)=mean(yd); continue; end
        w=(1-(abs(xd-xs(i))/dmax).^3).^3; W=diag(w);
        A=[ones(numel(xd),1),xd]; b=(A.'*W*A)\(A.'*W*yd); ys(i)=b(1)+b(2)*xs(i);
    end
    good=isfinite(ys); xs=xs(good); ys=ys(good);
end
