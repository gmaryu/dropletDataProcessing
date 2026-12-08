function out = plotGMMprojection(summary, featTables, varargin)
% plotGMMprojection
%   Presentation figure arguing that the GMM 3-group clustering is reasonable,
%   by showing the groups separating in a 2-D projection of the FULL
%   (multi-D) feature space used for clustering.
%
%   Main figure  : one clean panel (default Fisher-LDA, 5D->2D) with the GMM
%                  decision regions as a translucent background and 95%
%                  confidence ellipses per phase. Meant for the main slide.
%   Extra figures: PCA projection (unsupervised reference) and LDA axis
%                  loadings ("what drives the separation") as SEPARATE figures,
%                  intended for hidden/back-up slides.
%
% INPUT
%   summary    : the pipeline summary struct (e.g. out_Summary) with field
%                  .gmm.model : struct with sub-fields
%                       .model    fitted gmdistribution (STANDARDIZED space)
%                       .mean_    1xP standardization means
%                       .std_     1xP standardization stds
%                       .phaseMap kx1 GMM component index -> phase label
%                       .featNames 1xP feature names (the clustering features)
%   featTables : the per-batch feature table(s) that actually contain the P
%                clustering-feature columns (e.g. Ts). Required because
%                `summary` stores only the 2-D display features, not the P-D
%                feature matrix. Accepts:
%                  - cell array of tables (one per batch), or
%                  - a single table.
%
% NAME-VALUE OPTIONS
%   'Subset'      ('rep')  : 'rep' uses featTables{RepIndex} (the batch the GMM
%                            was fit on); 'all' concatenates every table.
%   'RepIndex'    (1)      : which cell of featTables is the representative batch.
%   'Projection'  ('lda')  : 'lda' or 'pca' for the MAIN panel.
%   'Colors'      (viridis-3) : Kx3 RGB, aligned to sorted phase labels.
%   'ClusterNames'("Phase k") : legend names, one per phase.
%   'ShowGMMBackground' (true): overlay GMM decision regions on the main panel.
%   'ShowEllipse'  (true)  : draw 95% confidence ellipses.
%   'Extras'       (true)  : also create the PCA and loadings figures.
%   'GridN'        (240)   : background grid resolution.
%   'SaveDir'      ("")    : if nonempty, save PNG (300 dpi) + FIG for every figure.
%   'FigName'      ("gmm_3group") : base file name for saving.
%
% OUTPUT
%   out : struct with fields
%           .fig            main figure handle
%           .figPCA         PCA figure handle ([] if Extras=false)
%           .figLoadings    loadings figure handle ([] if Extras=false)
%           .L, .S          Nx2 LDA / PCA scores
%           .W, .pcaCoeff   Px2 projection matrices
%           .ldaLoadings    Px2 unit-normalized LDA loadings
%           .ldaExplained   1x2 % of between-class separability per LDA axis
%           .pcaExplained   1x2 % variance per PC
%           .phase          Nx1 GMM phase labels used
%           .silhouette5D   mean silhouette in the FULL P-D space (honest metric)
%           .silhouette2D   mean silhouette in the 2-D LDA space
%           .featNames      1xP feature names
%
% NOTE
%   Phase labels are the GMM's own hard assignment (cluster()+phaseMap), so this
%   figure is about GMM validity, not the supervised predictions. LDA maximizes
%   separation of those labels; report the FULL-space silhouette (out.silhouette5D)
%   as the honest, projection-independent separation number, and use PCA as the
%   unsupervised cross-check.
%
% EXAMPLE
%   out = visualization.plotGMMprojection(out_Summary, Ts);                 % rep batch, LDA
%   out = visualization.plotGMMprojection(out_Summary, Ts, 'Subset','all'); % all droplets

% ----- default color set (viridis 3) -----
defaultColors = [0.267 0.005 0.329;    % Phase 1
                 0.128 0.567 0.551;    % Phase 2
                 0.993 0.906 0.144];   % Phase 3

% ----- parse options -----
p = inputParser;
addParameter(p,'Subset','rep',@(s)any(strcmpi(s,{'rep','all'})));
addParameter(p,'RepIndex',1,@(x)isnumeric(x)&&isscalar(x)&&x>=1);
addParameter(p,'Projection','lda',@(s)any(strcmpi(s,{'lda','pca'})));
addParameter(p,'Colors',defaultColors,@(c)isnumeric(c)&&size(c,2)==3);
addParameter(p,'ClusterNames',[],@(x)isempty(x)||isstring(x)||iscellstr(x));
addParameter(p,'ShowGMMBackground',true,@(x)islogical(x)&&isscalar(x));
addParameter(p,'ShowEllipse',true,@(x)islogical(x)&&isscalar(x));
addParameter(p,'Extras',true,@(x)islogical(x)&&isscalar(x));
addParameter(p,'GridN',240,@(x)isnumeric(x)&&isscalar(x)&&x>=20);
addParameter(p,'SaveDir',"",@(x)ischar(x)||isstring(x));
addParameter(p,'FigName',"gmm_3group",@(x)ischar(x)||isstring(x));
parse(p,varargin{:});
opt = p.Results;

% ----- pull the fitted GMM + standardization -----
M   = summary.gmm.model;
gm  = M.model;
mu0 = M.mean_(:).';
sd0 = M.std_(:).';
phaseMap  = M.phaseMap(:);
featNames = string(M.featNames(:)).';
P = numel(featNames);

% ----- assemble the P-D feature matrix from the feature table(s) -----
X = getFeatureMatrix(featTables, featNames, opt.Subset, opt.RepIndex);

% ----- standardize + GMM phase labels (the clustering result) -----
ok = all(~isnan(X),2);
Z  = (X(ok,:) - mu0) ./ sd0;
comp  = cluster(gm, Z);
phase = phaseMap(comp);

cls = unique(phase);
K   = numel(cls);
colors = opt.Colors(1:K,:);
if isempty(opt.ClusterNames)
    clusterNames = "Phase " + string(cls(:)).';
else
    clusterNames = string(opt.ClusterNames(:)).';
end
counts = arrayfun(@(c) sum(phase==c), cls(:)).';
legNames = clusterNames + " (n=" + string(counts) + ")";
idxOf = @(v) arrayfun(@(vi) firstIdx(cls==vi), v(:));

% ----- Fisher LDA (P -> 2) -----
[W, lamAll] = localLDA(Z, phase, cls);
L = Z * W;
for a = 1:2                                  % sign: dominant loading positive
    [~,im] = max(abs(W(:,a)));  s = sign(W(im,a)); if s==0, s=1; end
    W(:,a) = W(:,a)*s;  L(:,a) = L(:,a)*s;
end
ldaLoadings  = W ./ vecnorm(W);
ldaExplained = 100 * lamAll(1:2) / sum(lamAll(lamAll>0) + eps);

% ----- PCA (unsupervised) -----
[coeff, score, ~, ~, explained] = pca(Z);
pcOff = mean(Z,1);
S     = score(:,1:2);
pcC   = coeff(:,1:2);
pcEx  = explained(1:2).';

% ----- separation metrics -----
sil5D = NaN; sil2D = NaN;
try, sil5D = mean(silhouette(Z, phase)); end %#ok<TRYNC>
try, sil2D = mean(silhouette(L, phase)); end %#ok<TRYNC>

subsetTxt = ternary(strcmpi(opt.Subset,'rep'),'rep batch','all batches');

% =====================  MAIN PANEL  =====================
fig = figure('Color','w','Position',[0 0 300 300]);
ax  = axes(fig); hold(ax,'on');
if strcmpi(opt.Projection,'lda')
    Y2 = L;  A = W;  off = zeros(1,P);
    xl = sprintf('LDA 1 (%.0f%%)', ldaExplained(1));
    yl = sprintf('LDA 2 (%.0f%%)', ldaExplained(2));
    projTxt = 'Fisher LDA';
else
    Y2 = S;  A = pcC; off = pcOff;
    xl = sprintf('PC 1 (%.0f%%)', pcEx(1));
    yl = sprintf('PC 2 (%.0f%%)', pcEx(2));
    projTxt = 'PCA';
end
xr = rangePad(Y2(:,1),0.06);  yr = rangePad(Y2(:,2),0.06);
if opt.ShowGMMBackground
    drawGMMbackground(ax, gm, phaseMap, A, off, cls, colors, idxOf, xr, yr, opt.GridN);
end
h = gobjects(1,K);
for i = 1:K
    m = (phase==cls(i));
    h(i) = scatter(ax, Y2(m,1), Y2(m,2), 32, colors(i,:), 'filled', ...
        'MarkerFaceAlpha',0.75, 'MarkerEdgeColor',0.55*colors(i,:), 'LineWidth',0.4);
    if opt.ShowEllipse, drawEllipse(ax, Y2(m,:), 0.6*colors(i,:)); end
end
xlim(ax,xr); ylim(ax,yr); box(ax,'on'); grid(ax,'on'); ax.Layer='top'; ax.FontSize=12;
xlabel(ax,xl); ylabel(ax,yl);
ttl = sprintf('GMM 3 groups in feature space  (%s, %s)', projTxt, subsetTxt);
title(ax, ttl, 'FontWeight','bold');
lg = legend(ax, h, legNames, 'Location','best', 'AutoUpdate','off');
lg.FontSize = 11;
% honest separation annotation
annTxt = sprintf('silhouette (%dD) = %.2f', P, sil5D);
text(ax, 0.03, 0.03, annTxt, 'Units','normalized', 'FontSize',10, ...
     'VerticalAlignment','bottom', 'BackgroundColor',[1 1 1 0.6]);

% =====================  EXTRA FIGURES (hidden slides)  =====================
figPCA = []; figLoad = [];
if opt.Extras
    % ---- PCA reference ----
    figPCA = figure('Color','w','Position',[730 90 560 500]);
    axp = axes(figPCA); hold(axp,'on');
    for i = 1:K
        m = (phase==cls(i));
        scatter(axp, S(m,1), S(m,2), 30, colors(i,:), 'filled', ...
            'MarkerFaceAlpha',0.75, 'MarkerEdgeColor',0.55*colors(i,:), 'LineWidth',0.4);
        if opt.ShowEllipse, drawEllipse(axp, S(m,:), 0.6*colors(i,:)); end
    end
    box(axp,'on'); grid(axp,'on'); axp.FontSize=12;
    xlabel(axp,sprintf('PC 1 (%.0f%%)',pcEx(1)));
    ylabel(axp,sprintf('PC 2 (%.0f%%)',pcEx(2)));
    title(axp,'PCA (unsupervised reference)','FontWeight','bold');
    legend(axp, clusterNames, 'Location','best','AutoUpdate','off');

    % ---- LDA loadings: what drives the separation ----
    figLoad = figure('Color','w','Position',[730 90 720 420]);
    tlL = tiledlayout(figLoad,1,2,'TileSpacing','compact','Padding','compact');
    title(tlL,'What drives the LDA separation (standardized-feature loadings)','FontWeight','bold');
    [~, ord] = sort(abs(ldaLoadings(:,1)),'descend');
    catN = categorical(featNames(ord), featNames(ord));
    for a = 1:2
        axl = nexttile(tlL);
        b = barh(axl, catN, ldaLoadings(ord,a), 0.7);
        b.FaceColor='flat';
        pos = ldaLoadings(ord,a) >= 0;
        b.CData(pos,:)  = repmat([0.20 0.45 0.75], sum(pos),1);
        b.CData(~pos,:) = repmat([0.80 0.35 0.30], sum(~pos),1);
        set(axl,'YDir','reverse','TickLabelInterpreter','none'); grid(axl,'on'); box(axl,'on');
        xline(axl,0,'k-');
        xlabel(axl,sprintf('loading on LDA %d',a));
        title(axl,sprintf('LDA %d  (%.0f%%)',a,ldaExplained(a)));
    end
end

% ----- optional save -----
if strlength(string(opt.SaveDir)) > 0
    sd = char(opt.SaveDir);
    if ~exist(sd,'dir'), mkdir(sd); end
    base = fullfile(sd, char(opt.FigName));
    saveFig(fig,      [base '_main']);
    if opt.Extras
        saveFig(figPCA,  [base '_pca']);
        saveFig(figLoad, [base '_loadings']);
    end
    fprintf('Saved figures to: %s*\n', base);
end

% ----- console summary -----
fprintf('[plotGMMprojection] %s, N=%d, K=%d  |  silhouette %dD=%.2f, 2D(LDA)=%.2f\n', ...
    subsetTxt, numel(phase), K, P, sil5D, sil2D);

% ----- output -----
out = struct('fig',fig,'figPCA',figPCA,'figLoadings',figLoad, ...
             'L',L,'S',S,'W',W,'pcaCoeff',pcC,'ldaLoadings',ldaLoadings, ...
             'ldaExplained',ldaExplained,'pcaExplained',pcEx,'phase',phase, ...
             'silhouette5D',sil5D,'silhouette2D',sil2D,'featNames',featNames);
end
% ======================================================================
%                           local functions
% ======================================================================
function X = getFeatureMatrix(featTables, featNames, subset, repIdx)
% Extract the P clustering-feature columns from the provided table(s).
if istable(featTables)
    T = featTables;
elseif iscell(featTables)
    if strcmpi(subset,'rep')
        assert(repIdx<=numel(featTables), 'RepIndex %d exceeds numel(featTables)=%d.', repIdx, numel(featTables));
        T = featTables{repIdx};
    else
        T = vertcat(featTables{:});
    end
else
    error('featTables must be a table or a cell array of tables.');
end
vn = string(T.Properties.VariableNames);
missing = featNames(~ismember(featNames, vn));
assert(isempty(missing), 'Feature table is missing column(s): %s', strjoin(missing, ', '));
X = T{:, cellstr(featNames)};
end

function [W, lam] = localLDA(Z, y, cls)
% Generalized-eigenproblem Fisher LDA -> top-2 discriminant directions.
p = size(Z,2);  mu = mean(Z,1);
Sw = zeros(p); Sb = zeros(p);
for i = 1:numel(cls)
    Zi = Z(y==cls(i),:);  mi = mean(Zi,1);
    Sw = Sw + (Zi-mi)'*(Zi-mi);
    Sb = Sb + size(Zi,1)*(mi-mu)'*(mi-mu);
end
Sw = Sw + 1e-6*trace(Sw)/p*eye(p);
[V,D] = eig(Sb, Sw);
lam = real(diag(D));  [lam,ix] = sort(lam,'descend');
V = real(V(:,ix));  V = V ./ vecnorm(V);
W = V(:,1:2);
end

function drawGMMbackground(ax, gm, phaseMap, A, off, cls, colors, idxOf, xr, yr, gridN)
% Project each GMM component through the linear map (point2 = (z-off)*A) and
% paint argmax decision regions as a pastel background.
Kc = gm.NumComponents;  w = gm.ComponentProportion;
mu2 = zeros(Kc,2);  Sig2 = zeros(2,2,Kc);
for k = 1:Kc
    Sk = componentCov(gm,k);
    mu2(k,:)    = (gm.mu(k,:) - off) * A;
    Sig2(:,:,k) = A' * Sk * A + 1e-9*eye(2);
end
xg = linspace(xr(1),xr(2),gridN);  yg = linspace(yr(1),yr(2),gridN);
[GX,GY] = meshgrid(xg,yg);  G = [GX(:) GY(:)];
dens = zeros(size(G,1),Kc);
for k = 1:Kc, dens(:,k) = w(k)*mvnpdf(G, mu2(k,:), Sig2(:,:,k)); end
[~,comp] = max(dens,[],2);
row = idxOf(phaseMap(comp));
RGB = ones(numel(comp),3);
for i = 1:numel(cls)
    sel = (row==i);
    RGB(sel,:) = repmat(0.30*colors(i,:) + 0.70, sum(sel),1);
end
image(ax, xg, yg, reshape(RGB,gridN,gridN,3), 'AlphaData',0.55);
set(ax,'YDir','normal');
contour(ax, GX, GY, reshape(row,gridN,gridN), 0.5:1:(numel(cls)-0.5), ...
        'LineColor',[0.4 0.4 0.4], 'LineWidth',0.75);
end

function S = componentCov(gm, k)
Sig = gm.Sigma;  diagonal = (size(Sig,1)==1);
kk = min(k, size(Sig,3));
if diagonal, S = diag(Sig(1,:,kk)); else, S = Sig(:,:,kk); end
end

function drawEllipse(ax, Pxy, col)
if size(Pxy,1) < 3, return; end
c = mean(Pxy,1); C = cov(Pxy);
[V,D] = eig(C); t = linspace(0,2*pi,120); r = sqrt(chi2inv(0.95,2));
ell = (V*sqrt(D)*r*[cos(t);sin(t)])' + c;
plot(ax, ell(:,1), ell(:,2), '-', 'Color',col, 'LineWidth',2.0,'HandleVisibility','off');
end

function r = rangePad(v, frac)
lo = min(v); hi = max(v); d = hi-lo; if d==0, d = 1; end
r = [lo-frac*d, hi+frac*d];
end

function j = firstIdx(mask)
j = find(mask,1); if isempty(j), j = NaN; end
end

function saveFig(f, base)
if isempty(f) || ~isgraphics(f), return; end
f.Renderer = 'painters';                                   % vector renderer (opengl would rasterise)
exportgraphics(f, [base '.pdf'], 'ContentType','vector');  % Illustrator-editable master
exportgraphics(f, [base '.png'], 'Resolution',300);        % raster preview
savefig(f, [base '.fig']);
end

function v = ternary(cond, a, b)
if cond, v = a; else, v = b; end
end
