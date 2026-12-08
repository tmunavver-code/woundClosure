function fig = plotEdgeForceVectors(celldata, param, edgeForceData, titleStr, scales)
%PLOTEDGEFORCEVECTORS Two-panel plot of the forces acting on every cell edge.
%
% Left panel - edge tension T (perimeter tension of the neighbouring cells,
%   plus the purse-string tension on wound edges). A tension acts on both
%   ends of an edge, so it is drawn as an equal and opposite pair of arrows
%   at the two vertices: pointing inward (red) when the edge is contractile
%   (T > 0), outward (blue) when it is extensile (T < 0).
% Right panel - net pressure force on each edge. Each neighbouring cell
%   pushes the edge away from its own interior with force Pi*L, where
%   Pi = -2 ka (A - 1) is the cell pressure and L the edge length; the arrow
%   at the edge midpoint is the sum over the (one or two) neighbouring cells.
% Wound edges are drawn thicker in both panels.
%
% scales (optional) fixes the arrow lengths so frames can be compared:
%   scales.tension  - arrow length per unit tension   (default 0.2)
%   scales.pressure - arrow length per unit force     (default 2.0)
% A reference arrow of known size is drawn under each panel.

if nargin < 4, titleStr = ''; end
if nargin < 5 || isempty(scales), scales = struct(); end
if ~isfield(scales, 'tension'),  scales.tension  = 0.2; end
if ~isfield(scales, 'pressure'), scales.pressure = 2.0; end
refTension = 1.0;    % size of the reference arrows
refPressure = 0.2;

Lx = param.Lx;
Ly = param.Ly;
nEdges = numel(edgeForceData);

% Cell pressure and centroid (periodic), with wound-margin stiffening
cellPressure = zeros(celldata.nCells, 1);
cellCentre = zeros(celldata.nCells, 2);
for c = 1:celldata.nCells
    vertices = celldata.connec{c};
    if numel(vertices) < 3, continue; end
    ka = param.ka;
    if isfield(param, 'cellIDtoContract') && ismember(c, param.cellIDtoContract) ...
            && isfield(celldata, 'ka_wound_factor_current')
        ka = ka * celldata.ka_wound_factor_current;
    end
    cellPressure(c) = -2 * ka * (celldata.A(c) - 1);
    xy = celldata.r(vertices, :);
    d = xy - xy(1, :);
    d(:,1) = d(:,1) - Lx * round(d(:,1) / Lx);
    d(:,2) = d(:,2) - Ly * round(d(:,2) / Ly);
    cellCentre(c, :) = xy(1, :) + mean(d, 1);
end

% Arrow data
tailT = zeros(2*nEdges, 2); vecT = zeros(2*nEdges, 2); signT = zeros(2*nEdges, 1);
tailP = zeros(nEdges, 2);   vecP = zeros(nEdges, 2);
tension = zeros(nEdges, 1); isWound = false(nEdges, 1);
for e = 1:nEdges
    E = edgeForceData(e);
    L = E.length;
    if L < 1e-10, continue; end
    t = E.edgeVec / L;                     % unit tangent v1 -> v2
    n = [-t(2), t(1)];                     % unit normal
    r1 = celldata.r(E.v1, :);
    r2 = r1 + E.edgeVec;
    mid = r1 + 0.5 * E.edgeVec;
    T = E.total_tension;
    tension(e) = T;
    isWound(e) = E.isWoundEdge;

    % Tension: equal and opposite forces on the two end vertices
    lenT = scales.tension * T;
    tailT(2*e-1, :) = r1;  vecT(2*e-1, :) =  lenT * t;
    tailT(2*e, :)   = r2;  vecT(2*e, :)   = -lenT * t;
    signT(2*e-1:2*e) = sign(T);

    % Pressure: each neighbouring cell pushes the edge away from itself
    F = [0, 0];
    for c = E.cellIDs
        toEdge = mid - cellCentre(c, :);
        toEdge(1) = toEdge(1) - Lx * round(toEdge(1) / Lx);
        toEdge(2) = toEdge(2) - Ly * round(toEdge(2) / Ly);
        outward = sign(dot(toEdge, n)) * n;
        F = F + cellPressure(c) * L * outward;
    end
    tailP(e, :) = mid;
    vecP(e, :) = scales.pressure * F;
end

fig = figure('visible', 'off', 'Position', [50 50 1500 760]);

% ---- Left: tension ----
subplot(1, 2, 1); hold on;
drawEdges(celldata, edgeForceData, tension, isWound, Lx, Ly);
c = signT > 0;
quiver(tailT(c,1), tailT(c,2), vecT(c,1), vecT(c,2), 0, ...
    'Color', [0.80 0.10 0.10], 'LineWidth', 1.3, 'MaxHeadSize', 0.5);
c = signT < 0;
quiver(tailT(c,1), tailT(c,2), vecT(c,1), vecT(c,2), 0, ...
    'Color', [0.10 0.25 0.85], 'LineWidth', 1.3, 'MaxHeadSize', 0.5);
title('Edge tension (arrows on both end vertices)');
finishAxes(Lx, Ly);
referenceArrow(scales.tension * refTension, [0.80 0.10 0.10], ...
    sprintf('= tension %.1f      red: contractile (T>0)   blue: extensile (T<0)', refTension));

% ---- Right: pressure ----
subplot(1, 2, 2); hold on;
drawEdges(celldata, edgeForceData, [], isWound, Lx, Ly);
quiver(tailP(:,1), tailP(:,2), vecP(:,1), vecP(:,2), 0, ...
    'Color', [0.05 0.45 0.20], 'LineWidth', 1.3, 'MaxHeadSize', 0.5);
title('Net pressure force on each edge (at midpoint)');
finishAxes(Lx, Ly);
referenceArrow(scales.pressure * refPressure, [0.05 0.45 0.20], ...
    sprintf('= force %.1f   (net push \\Sigma \\Pi L from the neighbouring cells)', refPressure));

if ~isempty(titleStr)
    sgtitle(titleStr, 'FontSize', 12, 'FontWeight', 'bold');
end
end


function drawEdges(celldata, edgeForceData, tension, isWound, Lx, Ly)
% Draw every edge in light grey (or coloured by tension), wound edges thick.
nEdges = numel(edgeForceData);
useColour = ~isempty(tension);
if useColour
    tmax = max(abs(tension));
    if tmax < 1e-12, tmax = 1; end
end
for e = 1:nEdges
    E = edgeForceData(e);
    if E.length < 1e-10, continue; end
    r1 = celldata.r(E.v1, :);
    r2 = r1 + E.edgeVec;
    colour = [0.75 0.75 0.75];
    if useColour
        s = min(1, abs(tension(e)) / tmax);
        if tension(e) >= 0
            colour = [1, 1 - 0.7*s, 1 - 0.7*s];
        else
            colour = [1 - 0.7*s, 1 - 0.7*s, 1];
        end
    end
    width = 0.8;
    if isWound(e)
        width = 2.5;
        if ~useColour, colour = [0.85 0.10 0.55]; end
    end
    plot([r1(1) r2(1)], [r1(2) r2(2)], '-', 'Color', colour, 'LineWidth', width);
end
end


function finishAxes(Lx, Ly)
rectangle('Position', [0 0 Lx Ly], 'EdgeColor', [0.5 0.5 0.5], 'LineStyle', '--');
axis equal;
xlim([-0.5 Lx + 0.5]);
ylim([-1.4 Ly + 0.5]);
set(gca, 'XTick', [], 'YTick', []);
box on;
hold off;
end


function referenceArrow(len, colour, label)
% Draw a reference arrow of the given length below the tissue, with a label.
hold on;
quiver(0.3, -0.85, len, 0, 0, 'Color', colour, 'LineWidth', 1.8, 'MaxHeadSize', 0.8);
text(0.45 + len, -0.85, label, 'FontSize', 9);
hold off;
end
