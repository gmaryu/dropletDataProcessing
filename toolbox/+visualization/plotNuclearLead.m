function fig = plotNuclearLead(nl, condNames, opts)
%PLOTNUCLEARLEAD  Figure for postprocessing.analyzeNuclearLead (H2: the nucleus leads
% mitotic entry more when Chk1 is higher).
%   (1) NEB-aligned median Cdk1 activity, nucleus (dashed, ends at NEB) and cytoplasm
%       (solid), both arms; normalised per cycle so 0 = interphase cytoplasmic minimum,
%       1 = cytoplasmic peak. Shaded = IQR of the cytoplasm.
%   (2)-(6) nucEarly, nucNEB, fCytoNEB, NEBtoPeak, dNC vs cycle-start N/C with LOWESS per arm; titles
%       carry the matched high-minus-low gap (95% CI, p) and the H2 prediction.
%
% INPUTS
%   nl        : analyzeNuclearLead output
%   condNames : condition labels; opts.controlName = high-Chk1 arm (blue)
%   opts      : .controlName, .title, .saveDir
%
% OUTPUT
%   fig : figure handle.

arguments
    nl struct
    condNames string
    opts.controlName string = ""
    opts.title string = ""
    opts.saveDir string = ""
end
if strlength(opts.controlName)==0, opts.controlName = condNames(1); end
hi = opts.controlName; lo = condNames(condNames~=hi);
arms = [hi lo]; cols = [0.15 0.35 0.75; 0.85 0.35 0.10];
T = nl.cycles; E = nl.effects;

fig = figure("Color","w","Position",[60 60 1500 820]);
tl = tiledlayout(fig, 2, 3, "TileSpacing","compact","Padding","compact");
ttl = "Nuclear vs cytoplasmic Cdk1 at mitotic entry (" + hi + " = high Chk1)";
if strlength(opts.title) > 0, ttl = opts.title; end
title(tl, ttl, "FontWeight","bold", "Interpreter","none");

% ---- (1) NEB-aligned traces ------------------------------------------------------
ax = nexttile(tl,1); hold(ax,"on"); h = gobjects(0); ht = strings(0,1);
for a = 1:2
    al = nl.aligned.(matlab.lang.makeValidName(arms(a)));
    ok = isfinite(al.cytoQ25) & isfinite(al.cytoQ75);
    fill(ax, [al.t(ok) fliplr(al.t(ok))], [al.cytoQ25(ok) fliplr(al.cytoQ75(ok))], cols(a,:), ...
        "FaceAlpha",0.12, "EdgeColor","none", "HandleVisibility","off");
    h(end+1) = plot(ax, al.t, al.cytoMed, "-",  "Color",cols(a,:), "LineWidth",2); %#ok<AGROW>
    ht(end+1) = arms(a) + " cytoplasm (n=" + al.n + ")"; %#ok<AGROW>
    h(end+1) = plot(ax, al.t, al.nucMed,  "--", "Color",cols(a,:), "LineWidth",2); %#ok<AGROW>
    ht(end+1) = arms(a) + " nucleus"; %#ok<AGROW>
end
xline(ax, 0, ":", "NEB", "Color",[.4 .4 .4], "HandleVisibility","off");
yline(ax, [0 1], ":", "Color",[.6 .6 .6], "HandleVisibility","off");
grid(ax,"on"); ax.GridAlpha = 0.12;
xlabel(ax,"time relative to NEB (min)"); ylabel(ax,"Cdk1 activity (0 = interphase cyto min, 1 = cyto peak)");
title(ax,"NEB-aligned median activity");
legend(ax, h, ht, "Location","northwest","Box","off","Interpreter","none","FontSize",8);

% ---- (2)-(4) per-cycle measures vs start N/C -------------------------------------
spec = {"nucEarly", "nuclear activity, early interphase (/amp)"; ...
        "nucNEB",   "nuclear activity just before NEB (/amp)"; ...
        "fCytoNEB", "cytoplasmic activation at NEB (fraction)"; ...
        "NEBtoPeak","NEB \rightarrow peak (min)"; ...
        "dNC",      "nuclear-over-cyto rise during interphase (/amp)"};
for p = 1:size(spec,1)
    ax = nexttile(tl, p+1); hold(ax,"on");
    q = spec{p,1};
    for a = 1:2
        m = T.Condition==arms(a) & isfinite(T.(q)) & isfinite(T.logNC0);
        x = T.logNC0(m); y = T.(q)(m);
        if a == 1
            scatter(ax, 10.^x, y, 10, cols(a,:), "filled", "MarkerFaceAlpha",0.25, "MarkerEdgeColor","none", "HandleVisibility","off");
        else
            scatter(ax, 10.^x, y, 12, cols(a,:), "MarkerEdgeAlpha",0.4, "LineWidth",0.5, "HandleVisibility","off");
        end
        [xs, ys] = lowessGrid(x, y, 0.5);
        plot(ax, 10.^xs, ys, "-", "Color",[1 1 1 0.8], "LineWidth",4, "HandleVisibility","off");
        plot(ax, 10.^xs, ys, "-", "Color",cols(a,:), "LineWidth",2, "DisplayName",arms(a));
    end
    set(ax,"XScale","log"); grid(ax,"on"); ax.GridAlpha = 0.12;
    yy = T.(q)(isfinite(T.(q))); if ~isempty(yy), ylim(ax, prctile(yy,[1 99]) + [-0.05 0.05]*range(prctile(yy,[1 99]))); end
    xlabel(ax,"Cycle-start N/C"); ylabel(ax, spec{p,2});
    e = E(E.Quantity==q,:);
    title(ax, sprintf("%s: %s-%s = %+.3g [%+.3g, %+.3g], p=%.2g  (H2: %s)", q, hi, lo, ...
        e.Gap_highMinusLow, e.CILo, e.CIHi, e.P, e.H2prediction), "Interpreter","none", "FontSize",9);
    if p == 1, legend(ax, "Location","best","Box","off"); end
end

if strlength(opts.saveDir) > 0
    if ~isfolder(opts.saveDir), mkdir(opts.saveDir); end
    base = fullfile(opts.saveDir, "nuclear_lead_H2");
    fig.Renderer = "painters";
    exportgraphics(fig, base + ".png", "Resolution",200);
    % Vector PDF of several thousand scatter points can hit a transient Java I/O
    % timeout under matlab -batch; retry once, then keep the PNG/.fig and warn.
    for attempt = 1:2
        try
            exportgraphics(fig, base + ".pdf", "ContentType","vector");
            break
        catch err
            if attempt == 2
                warning("plotNuclearLead:pdf", "PDF export failed (%s); PNG and .fig saved.", err.message);
            end
        end
    end
    fig.Visible = "on";
    savefig(fig, base + ".fig");
    fprintf("saved to %s\n", opts.saveDir);
end
end

function [xs, ys] = lowessGrid(x, y, span)
    x = x(:); y = y(:); ok = isfinite(x) & isfinite(y); x = x(ok); y = y(ok);
    n = numel(x); if n < 5, xs = []; ys = []; return; end
    xs = linspace(min(x), max(x), min(80, n)); ys = nan(size(xs));
    k = max(5, round(span*n));
    for i = 1:numel(xs)
        [~, idx] = mink(abs(x - xs(i)), k);
        xd = x(idx); yd = y(idx); dmax = max(abs(xd - xs(i)));
        if dmax <= 0, ys(i) = mean(yd); continue; end
        w = (1 - (abs(xd - xs(i))/dmax).^3).^3;
        sw = sum(w); mx = sum(w.*xd)/sw; my = sum(w.*yd)/sw; sxx = sum(w.*(xd-mx).^2);
        if sxx <= eps, ys(i) = my; else, ys(i) = my + sum(w.*(xd-mx).*(yd-my))/sxx*(xs(i)-mx); end
    end
    ok = isfinite(ys); xs = xs(ok); ys = ys(ok);
end
