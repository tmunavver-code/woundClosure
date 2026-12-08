function [poly, description] = arbitraryWoundPolygon()
%ARBITRARYWOUNDPOLYGON Wound outline for arbitrary_geometry_3
% (polygon vertices in box coordinates, box 15 x 15).
description = 'Equilateral triangle (side 5.4)';
s = 5.4; c = [7.5, 7.3];
ang = deg2rad([90 210 330])';
poly = c + (s/sqrt(3))*[cos(ang), sin(ang)];
end
