function out = estimatePhaseTransitionNC(Ts, batchNames, labels, opts)
%ESTIMATEPHASETRANSITIONNC  At what N/C ratio does the Cdk1 P1->P2 transition occur?
%
% Tests whether the Cdk1-dynamics-defined Phase1 -> Phase2 transition (the switch
% from cytoplasm-like to nuclear-oriented activation) is gated at a specific
% nucleo-cytoplasmic (N/C) volume ratio, and whether that threshold is reproducible
% across extracts. Motivation: if the Cdk1-defined boundary sits at the same N/C
% range that governs synchronous divisions / the MBT in vivo, the Cdk1 activation
% mechanism and the in vivo cycle transition may share a common N/C timer.
%
% WHY THIS IS A MEANINGFUL (not circular) READOUT
%   The classifier NEVER uses N/C, period, volume, cycle number or condition — only
%   Cdk1 waveform shape. So "the phase boundary falls at N/C = X" is an emergent,
%   independent measurement.
%   CAVEAT: the P1/P2 shape axis (InterphaseTotalCytoRatioP90) is biologically
%   correlated with N/C, so a boundary somewhere in N/C is partly expected. The
%   genuinely independent corroboration is step [5]: the PERIOD (never used to
%   classify) changes regime at the same N/C.
%
% INFERENCE UNIT
%   Cycles are nested in droplets, droplets in extracts (batches). Generalising to
%   "the system" means resampling EXTRACTS, so the headline CI is the batch-level
%   bootstrap. The droplet-level bootstrap is reported too, but it understates the
%   uncertainty because it does not resample batches.
%
% USAGE
%   out = postprocessing.estimatePhaseTransitionNC(Ts, batchNames, labels);
%   out = postprocessing.estimatePhaseTransitionNC(Ts, batchNames, labels, "saveDir","results");
%
% OUTPUT struct: .nc50, .ciDroplet, .ciBatch, .perBatch, .glme, .p2p3, .breakpoint, .fig

arguments
    Ts cell
    batchNames string
    labels table
    opts.nBootDroplet (1,1) double = 2000
    opts.nBootBatch   (1,1) double = 2000
    opts.nBootBreak   (1,1) double = 1000
    opts.makeFig (1,1) logical = true
    opts.saveDir string = ""
    opts.sup = []          % optionally pass a precomputed runPhaseClassifierSupervised result
    opts.breakPhases (1,:) double = [1 2]   % phases used for the period-breakpoint fit ([1 2] = strict P1/P2 claim; [1 2 3] = all cycles)
end

phaseColors = [0.267 0.005 0.329;    % Phase 1
               0.128 0.567 0.551;    % Phase 2
               0.993 0.906 0.144];   % Phase 3

% ============================================================
% [0] classify every cycle (N/C not used by the classifier)
% ============================================================
if isempty(opts.sup)
    sup = postprocessing.runPhaseClassifierSupervised(Ts, batchNames, labels, "plot", false);
else
    sup = opts.sup;
end
C = sup.combined;
fprintf('\n================================================================\n');
fprintf(' N/C threshold of the Cdk1 P1->P2 transition\n');
fprintf(' cycles classified: n=%d  (P1=%d P2=%d P3=%d)\n', height(C), ...
    sum(C.PhasePred==1), sum(C.PhasePred==2), sum(C.PhasePred==3));
fprintf('================================================================\n');

% ============================================================
% [1] P1 vs P2 logistic regression on log(N/C)  ->  N/C50 boundary
%     logit P(Phase2) = b0 + b1*log(N/C);  boundary = exp(-b0/b1)
% ============================================================
m  = ismember(C.PhasePred,[1 2]) & C.InterphaseNCvolRatioMean>0 & ~isnan(C.InterphaseNCvolRatioMean);
x  = log(C.InterphaseNCvolRatioMean(m));
y  = double(C.PhasePred(m)==2);
bn = C.BatchName(m);
key = C.BatchName(m) + "|" + C.DropletID(m);       % droplet identity (unique within batch)

mdl = fitglm(x, y, 'Distribution','binomial');
b0 = mdl.Coefficients.Estimate(1); b1 = mdl.Coefficients.Estimate(2);
nc50 = exp(-b0/b1);
nc25 = exp((log(0.25/0.75)-b0)/b1); nc75 = exp((log(0.75/0.25)-b0)/b1);
fprintf('\n[1] P1 vs P2 logistic (n=%d: P1=%d, P2=%d)\n', sum(m), sum(y==0), sum(y==1));
fprintf('    b0=%.3f  b1=%.3f (p=%.1e)\n', b0, b1, mdl.Coefficients.pValue(2));
fprintf('    N/C50 = %.2f%%   25-75%% transition band = %.2f%% - %.2f%%\n', ...
    100*nc50, 100*min(nc25,nc75), 100*max(nc25,nc75));

% ============================================================
% [2] droplet-clustered bootstrap (avoids pseudoreplication within droplets)
% ============================================================
ciD = bootNC50(x, y, key, opts.nBootDroplet, 11);
fprintf('\n[2] droplet-clustered bootstrap : 95%% CI = [%.2f%%, %.2f%%]  (understates batch variability)\n', 100*ciD(1), 100*ciD(2));

% ============================================================
% [3] batch-level bootstrap  <-- HEADLINE uncertainty (extract = unit of generalisation)
% ============================================================
ciB = bootNC50(x, y, bn, opts.nBootBatch, 12);
fprintf('[3] BATCH-level bootstrap       : 95%% CI = [%.2f%%, %.2f%%]  <-- honest CI\n', 100*ciB(1), 100*ciB(2));

% ============================================================
% [4] mixed-effects logistic (batch random effect) + per-batch reproducibility
% ============================================================
tb = table(y, x, categorical(bn), 'VariableNames', {'P2','logNC','batch'});
try
    glme = fitglme(tb, 'P2 ~ 1 + logNC + (1 + logNC | batch)', 'Distribution','binomial');
catch
    glme = fitglme(tb, 'P2 ~ 1 + logNC + (1 | batch)', 'Distribution','binomial');
end
fe = fixedEffects(glme); nc50_glme = exp(-fe(1)/fe(2));
fprintf('[4] GLME (batch random effect)  : N/C50 = %.2f%%  (slope p=%.1e)\n', 100*nc50_glme, glme.Coefficients.pValue(2));

perBatch = nan(numel(batchNames),1);
fprintf('    per-batch N/C50:\n');
for b = 1:numel(batchNames)
    s = bn==batchNames(b);
    if nnz(s)<20 || numel(unique(y(s)))<2, fprintf('      %-10s (insufficient)\n', batchNames(b)); continue; end
    q = glmfit(x(s), y(s), 'binomial');
    perBatch(b) = exp(-q(1)/q(2));
    fprintf('      %-10s %.2f%%  (n=%d)\n', batchNames(b), 100*perBatch(b), nnz(s));
end
v = perBatch(~isnan(perBatch));
fprintf('    across extracts: median=%.2f%%  range=[%.2f%%, %.2f%%]  CV=%.2f\n', ...
    100*median(v), 100*min(v), 100*max(v), std(v)/mean(v));

% ============================================================
% [5] SPECIFICITY + INDEPENDENT CORROBORATION
%   (a) P2 vs P3: is that boundary also N/C-gated?  (expected NOT to be: P2/P3 is
%       separated by the Cdk1 slope axis, which is only weakly N/C-coupled)
%   (b) PERIOD: never used to classify. Does period itself change regime at the
%       same N/C?  Segmented (broken-stick) fit in log-log; breakpoint by grid
%       search, CI by batch-level bootstrap.
% ============================================================
m23 = ismember(C.PhasePred,[2 3]) & C.InterphaseNCvolRatioMean>0;
x23 = log(C.InterphaseNCvolRatioMean(m23)); y23 = double(C.PhasePred(m23)==3);
q23 = glmfit(x23, y23, 'binomial'); nc50_23 = exp(-q23(1)/q23(2));
ci23 = bootNC50(x23, y23, C.BatchName(m23), 1000, 13);
fprintf('\n[5a] P2 vs P3 boundary : N/C50=%.2f%%  95%%CI=[%.2f%%, %.2f%%]\n', 100*nc50_23, 100*ci23(1), 100*ci23(2));
fprintf('     => if the CI spans the whole range, N/C does NOT define this boundary\n');
fprintf('        (the N/C gate is SPECIFIC to P1->P2).\n');


mp = ismember(C.PhasePred, opts.breakPhases) & C.InterphaseNCvolRatioMean>0 ...
     & ~isnan(C.CycleLength) & C.CycleLength>0;
xp = log(C.InterphaseNCvolRatioMean(mp)); yp = log(C.CycleLength(mp)); bnp = C.BatchName(mp);
cand = log(logspace(log10(0.002), log10(0.08), 60));
bp = segBreak(xp, yp, cand);


rng(14); bpb = nan(opts.nBootBreak,1); ub = unique(bnp);
for i = 1:opts.nBootBreak
    pick = ub(randi(numel(ub), numel(ub), 1));
    idx = []; for j = 1:numel(pick), idx = [idx; find(bnp==pick(j))]; end %#ok<AGROW>
    bpb(i) = segBreak(xp(idx), yp(idx), cand);
end
cbp = prctile(bpb, [2.5 97.5]);
fprintf('[5b] PERIOD regime change (independent of the classifier):\n');
fprintf('     breakpoint = %.2f%%  95%%CI=[%.2f%%, %.2f%%]\n', 100*bp, 100*cbp(1), 100*cbp(2));
fprintf('     => compare with the Cdk1 P1->P2 boundary (%.2f%%): coincidence links the\n', 100*nc50);
fprintf('        Cdk1 activation-mode switch to the onset of period lengthening.\n');

% ============================================================
% Interpretation guardrails (printed so they travel with the numbers)
% ============================================================
fprintf('\n----- HOW FAR THIS CLAIM GOES -----\n');
fprintf(' * The N/C threshold is an emergent readout (N/C never used to classify).\n');
fprintf(' * Numerical agreement with an in vivo N/C threshold is CORRELATIVE:\n');
fprintf('   write "coincides with / is consistent with", not "demonstrates".\n');
fprintf(' * The mechanistic test is PERTURBATION: an intervention that shifts the in\n');
fprintf('   vivo transition should shift this N/C50 in the same direction.\n');
fprintf(' * Compare N/C definitions across systems before quoting agreement.\n');

% ============================================================
% Figure
% ============================================================
fig = gobjects(1);
if opts.makeFig
    fig = figure('Name','N/C threshold of P1->P2','Color','w','Position',[80 80 1250 420]);
    tl = tiledlayout(fig,1,3,'TileSpacing','compact','Padding','compact');

    ax = nexttile(tl); hold(ax,'on');           % (A) logistic
    xg = linspace(min(x),max(x),200); pg = 1./(1+exp(-(b0+b1*xg)));
    edges = linspace(min(x),max(x),18); [~,~,ib] = histcounts(x,edges);
    for k = 1:numel(edges)-1
        s = ib==k; if nnz(s)<8, continue; end
        scatter(ax, exp(mean(x(s))), mean(y(s)), 12+0.8*nnz(s), [.35 .35 .35],'filled','MarkerFaceAlpha',.6);
    end
    patch(ax,[ciB(1) ciB(2) ciB(2) ciB(1)],[0 0 1 1],[.8 .2 .2],'FaceAlpha',.10,'EdgeColor','none');
    plot(ax, exp(xg), pg, '-','Color',[.15 .2 .5],'LineWidth',2.2);
    xline(ax, nc50, '-','Color',[.8 .2 .2],'LineWidth',2,'Label',sprintf('N/C_{50}=%.2f%%',100*nc50));
    set(ax,'XScale','log'); ylim(ax,[0 1]); grid(ax,'on'); box(ax,'on');
    xlabel(ax,'N/C ratio'); ylabel(ax,'P(Phase 2 | N/C)');
    title(ax, sprintf('P1\\rightarrowP2 boundary  %.2f%% [%.2f-%.2f]',100*nc50,100*ciB(1),100*ciB(2)));

    ax = nexttile(tl); hold(ax,'on');           % (B) period breakpoint
    % context: cycles NOT used in the fit, greyed out
    mex = ~ismember(C.PhasePred, opts.breakPhases) & C.InterphaseNCvolRatioMean>0 ...
        & ~isnan(C.CycleLength) & C.CycleLength>0;
    scatter(ax, C.InterphaseNCvolRatioMean(mex), C.CycleLength(mex), 6, [.82 .82 .82], ...
        'filled','MarkerFaceAlpha',.25,'MarkerEdgeColor','none');
    % cycles used in the fit, coloured by phase
    for p = opts.breakPhases
        s = C.PhasePred==p & mp;
        scatter(ax, C.InterphaseNCvolRatioMean(s), C.CycleLength(s), 8, phaseColors(p,:), ...
            'filled','MarkerFaceAlpha',.35,'MarkerEdgeColor','none');
    end

    h = max(xp-log(bp),0); D = [ones(size(xp)) xp h]; bs = D\yp;
    xs = linspace(min(xp),max(xp),200)';
    plot(ax, exp(xs), exp([ones(size(xs)) xs max(xs-log(bp),0)]*bs), 'k-','LineWidth',2.2);
    xline(ax, bp, '-','Color',[.8 .2 .2],'LineWidth',2,'Label',sprintf('breakpoint=%.2f%%',100*bp));
    set(ax,'XScale','log','YScale','log'); grid(ax,'on'); box(ax,'on');
    xlabel(ax,'N/C ratio'); ylabel(ax,'Period (min)');
    title(ax, sprintf('Period regime change (P%s)  %.2f%% [%.2f-%.2f]', ...
    strjoin(string(opts.breakPhases),'+'), 100*bp, 100*cbp(1), 100*cbp(2)));
    ax = nexttile(tl); hold(ax,'on');           % (C) per-batch forest
    for b = 1:numel(batchNames)
        if isnan(perBatch(b)), continue; end
        plot(ax, 100*perBatch(b), b, 'o','MarkerSize',9,'MarkerFaceColor',[.25 .35 .6],'MarkerEdgeColor','none');
    end
    patch(ax,100*[ciB(1) ciB(2) ciB(2) ciB(1)],[0 0 numel(batchNames)+1 numel(batchNames)+1], ...
        [.8 .2 .2],'FaceAlpha',.12,'EdgeColor','none');
    xline(ax, 100*nc50, '-','Color',[.8 .2 .2],'LineWidth',2);
    set(ax,'YTick',1:numel(batchNames),'YTickLabel',batchNames,'XScale','log');
    ylim(ax,[0.4 numel(batchNames)+0.6]); grid(ax,'on'); box(ax,'on');
    xlabel(ax,'per-batch N/C_{50} (%)'); title(ax,'Reproducibility across extracts');

    title(tl, 'N/C threshold of the Cdk1 P1\rightarrowP2 transition','FontWeight','bold');
    if strlength(opts.saveDir) > 0
        if ~exist(opts.saveDir,'dir'), mkdir(opts.saveDir); end
        fig.Renderer = 'painters';                                 % vector renderer (opengl would rasterise)
        exportgraphics(fig, fullfile(opts.saveDir,'NC_threshold_P1P2.pdf'),'ContentType','vector');  % Illustrator-editable master
        exportgraphics(fig, fullfile(opts.saveDir,'NC_threshold_P1P2.png'),'Resolution',200);        % raster preview
        fprintf('\nsaved figure to %s\n', opts.saveDir);
    end
end

out = struct('nc50',nc50, 'band2575',[min(nc25,nc75) max(nc25,nc75)], ...
    'ciDroplet',ciD, 'ciBatch',ciB, 'nc50_glme',nc50_glme, 'perBatch',perBatch, ...
    'p2p3',struct('nc50',nc50_23,'ci',ci23), ...
    'breakpoint',struct('nc',bp,'ci',cbp), 'glme',glme, 'sup',sup, 'fig',fig);
end

% =====================================================================

function ci = bootNC50(x, y, grp, B, seed)
% Cluster bootstrap: resample the levels of grp (droplets or batches) with
% replacement, refit the logistic, and take percentile CI of N/C50.
    rng(seed);
    u = unique(grp); nc = nan(B,1);
    for i = 1:B
        pick = u(randi(numel(u), numel(u), 1));
        idx = [];
        for j = 1:numel(pick), idx = [idx; find(grp==pick(j))]; end %#ok<AGROW>
        yy = y(idx);
        if numel(unique(yy)) < 2, continue; end
        b = glmfit(x(idx), yy, 'binomial');
        if b(2) ~= 0, nc(i) = exp(-b(1)/b(2)); end
    end
    nc = nc(~isnan(nc) & nc>0 & nc<1);
    ci = prctile(nc, [2.5 97.5]);
end

function bp = segBreak(xp, yp, cand)
% Broken-stick (hinge) fit: y = a + b*x + c*max(x-bp,0). Grid-search the breakpoint
% that minimises SSE; returns it on the original (non-log) scale.
    sse = nan(size(cand));
    for i = 1:numel(cand)
        D = [ones(size(xp)) xp max(xp-cand(i),0)];
        r = yp - D*(D\yp);
        sse(i) = sum(r.^2);
    end
    [~,k] = min(sse);
    bp = exp(cand(k));
end
