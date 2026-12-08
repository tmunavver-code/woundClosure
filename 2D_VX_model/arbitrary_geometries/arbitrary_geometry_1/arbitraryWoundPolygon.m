function [poly, description] = arbitraryWoundPolygon()
%ARBITRARYWOUNDPOLYGON Wound outline for arbitrary_geometry_1
% (polygon vertices in box coordinates, box 15 x 15).
description = 'Rotated ellipse (semi-axes 3.0 x 1.4, tilted 20 deg)';
t = linspace(0, 2*pi, 120)'; t(end) = [];
a = 3.0; b = 1.4; phi = deg2rad(20); c = [7.5, 7.5];
x = a*cos(t); y = b*sin(t);
poly = [c(1) + x*cos(phi) - y*sin(phi), c(2) + x*sin(phi) + y*cos(phi)];
end
