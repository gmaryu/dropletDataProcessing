% Private helper shared within +postprocessing (see extractShapeFeatures.m).
function nucCycleInfo = addCycleWindowGeometry(nucCycleInfo, X, interval, P)
%ADDCYCLEWINDOWGEOMETRY  N/C volume ratio and nuclear volume at the START and END
% of each cycle's interphase, as context columns (never used for classification).
%
% START: the interphase MEAN N/C grows with the cycle's own duration (a long cycle
% lets the nucleus grow longer -> reverse causation period -> size). The start value
% is measured in a FIXED absolute-time window right after the interphase-start
% trough, so it is set before the cycle's length is known.
% END: the same-length window just before interphase end (nuclear-volume-defined,
% ~NEB) gives the N/C the nucleus reached. Start->end is interphase growth; end ->
% next cycle's start is the mitotic reset. Together they account for the per-cycle
% change of the start N/C exactly.
%
% Windows (length W = P.startGeometryWindowMin, clipped to the interphase):
%   start : [InterphaseStartFrame, +W]; if fewer than P.startGeometryMinValidPoints
%           finite frames (nucleus not yet re-formed), re-anchored at the first
%           finite frame after the trough.
%   end   : [InterphaseEndFrame - W, InterphaseEndFrame]; if too few finite frames,
%           re-anchored at the last finite frame before interphase end.
% End/growth values are NaN when the two window centres are closer than
% P.minGrowthDtMin (very short interphase — growth not resolvable).
%
% Adds columns:
%   StartNCvolRatio, StartNucVol   median in the start window
%   EndNCvolRatio,   EndNucVol     median in the end window
%   GrowthDtMin      time between the two window centres (min)
%   InterphaseDurMin (InterphaseEndFrame - InterphaseStartFrame) * interval

    n = height(nucCycleInfo);
    startNC = nan(n,1); startVol = nan(n,1); endNC = nan(n,1); endVol = nan(n,1);
    dtMin = nan(n,1);   intDur = nan(n,1);
    W  = max(1, round(P.startGeometryWindowMin / interval));   % window length in frames
    nT = size(X.NCvolRatio, 2);
    minPts = P.startGeometryMinValidPoints;

    for c = 1:n
        row = nucCycleInfo.TraceRow(c);
        f0  = nucCycleInfo.InterphaseStartFrame(c);
        fE  = nucCycleInfo.InterphaseEndFrame(c);
        if isnan(row) || isnan(f0), continue; end
        row = round(row); f0 = max(1, round(f0));
        if isnan(fE), fE = nT; end
        fE = min(nT, round(fE));
        if fE < f0, continue; end
        intDur(c) = (fE - f0) * interval;

        ncSeg  = X.NCvolRatio(row, f0:fE);
        volSeg = X.nucVol(row, f0:fE);
        m = numel(ncSeg);

        % ---- start window ----
        ws = 1:min(W+1, m);
        if nnz(isfinite(ncSeg(ws))) < minPts
            k0 = find(isfinite(ncSeg), 1, "first");
            if isempty(k0), continue; end
            ws = k0:min(k0+W, m);
            if nnz(isfinite(ncSeg(ws))) < minPts, continue; end
        end
        startNC(c)  = median(ncSeg(ws),  "omitnan");
        startVol(c) = median(volSeg(ws), "omitnan");

        % ---- end window ----
        we = max(1, m-W):m;
        if nnz(isfinite(ncSeg(we))) < minPts
            k1 = find(isfinite(ncSeg), 1, "last");
            if isempty(k1), continue; end
            we = max(1, k1-W):k1;
            if nnz(isfinite(ncSeg(we))) < minPts, continue; end
        end
        dt = (mean(we) - mean(ws)) * interval;
        if dt < P.minGrowthDtMin, continue; end
        endNC(c)  = median(ncSeg(we),  "omitnan");
        endVol(c) = median(volSeg(we), "omitnan");
        dtMin(c)  = dt;
    end

    nucCycleInfo.StartNCvolRatio  = startNC;
    nucCycleInfo.StartNucVol      = startVol;
    nucCycleInfo.EndNCvolRatio    = endNC;
    nucCycleInfo.EndNucVol        = endVol;
    nucCycleInfo.GrowthDtMin      = dtMin;
    nucCycleInfo.InterphaseDurMin = intDur;
end
