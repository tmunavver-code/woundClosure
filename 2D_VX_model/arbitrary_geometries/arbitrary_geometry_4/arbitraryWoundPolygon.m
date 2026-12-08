function [poly, description] = arbitraryWoundPolygon()
%ARBITRARYWOUNDPOLYGON Wound outline for arbitrary_geometry_4
% (polygon vertices in box coordinates, box 15 x 15).
description = 'Irregular lobed blob, r = 2.1(1 + 0.3cos3t + 0.12sin5t)';
t = linspace(0, 2*pi, 180)'; t(end) = [];
r = 2.1*(1 + 0.3*cos(3*t) + 0.12*sin(5*t)); c = [7.5, 7.5];
poly = c + [r.*cos(t), r.*sin(t)];
end
