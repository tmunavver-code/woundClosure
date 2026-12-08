function [poly, description] = arbitraryWoundPolygon()
%ARBITRARYWOUNDPOLYGON Wound outline for arbitrary_geometry_2
% (polygon vertices in box coordinates, box 15 x 15).
description = 'Rotated square (side 3.6, rotated 30 deg)';
s = 3.6; phi = deg2rad(30); c = [7.5, 7.5];
sq = 0.5*s*[-1 -1; 1 -1; 1 1; -1 1];
R = [cos(phi) -sin(phi); sin(phi) cos(phi)];
poly = sq*R' + c;
end
