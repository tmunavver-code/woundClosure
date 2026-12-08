function [celldata, cellsToRemove] = createArbitraryWound(celldata, poly, param)
%CREATEARBITRARYWOUND Remove every cell whose barycenter lies inside the
% polygon poly (N x 2, inside the box). Test helper for this folder only.

Lx = param.Lx;
Ly = param.Ly;
numCells = celldata.nCells;
cellCenters = zeros(numCells, 2);
for i = 1:numCells
    xy = celldata.r(celldata.connec{i}, :);
    ref = xy(1, :);
    d = xy - ref;
    d(:,1) = d(:,1) - Lx * round(d(:,1) / Lx);
    d(:,2) = d(:,2) - Ly * round(d(:,2) / Ly);
    cellCenters(i, :) = mod(ref + mean(d, 1), [Lx, Ly]);
end

inside = inpolygon(cellCenters(:,1), cellCenters(:,2), poly(:,1), poly(:,2));
cellsToRemove = find(inside)';
if isempty(cellsToRemove)
    error('No cells lie inside the wound polygon.');
end
fprintf('Creating arbitrary wound: removing %d cells.\n', numel(cellsToRemove));

cellsToKeep = setdiff(1:numCells, cellsToRemove);
celldata.connec = celldata.connec(cellsToKeep);
celldata.A = celldata.A(cellsToKeep);
celldata.Ainit = celldata.Ainit(cellsToKeep);
celldata.P = celldata.P(cellsToKeep);
celldata.nCells = numel(cellsToKeep);
celldata.verttocell = getVertexToCellIDMap(celldata.nMasterVertices, ...
    celldata.nCells, celldata.connec);
end
